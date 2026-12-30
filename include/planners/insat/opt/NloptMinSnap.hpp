#pragma once

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <vector>

#ifdef HAVE_NLOPT
#include <nlopt.hpp>
#endif

namespace ps
{
    namespace nlopt_opt
    {
        struct NloptSolveConfig
        {
            bool optimize_time = false; // true: joint SQP (z_p + T), false: fixed-T (HOP + SQP)
            double gamma = 0.0;
            double v_max = 10.0;
            double a_max = 6.0;
            double j_max = 20.0;
            double min_seg_t = 0.1;
            double max_seg_t = 20.0;
            int max_eval = 120;
            double xtol_rel = 1e-2;
            double ftol_rel = 1e-2;
            int samples_per_seg = 4; // interior collocation samples u in (0, 1)
        };

        struct NloptSolveResult
        {
            bool success = false;
            Eigen::VectorXd z_p;
            std::vector<double> durations;
            double objective = 0.0;
        };

        inline bool isAvailable()
        {
#ifdef HAVE_NLOPT
            return true;
#else
            return false;
#endif
        }

#ifdef HAVE_NLOPT
        // Thread-safe, lock-free Sequential Quadratic Programming (NLopt LD_SLSQP)
        // for degree-7 Minimum-Snap trajectories using the exact same d = d0 + M * z_p
        // parameterization as MinSnapPath (exact C^3 continuity & attitude constraints).
        struct NloptContext
        {
            const Eigen::VectorXd *d0 = nullptr;
            const Eigen::MatrixXd *M = nullptr;
            const std::vector<double> *t_fixed = nullptr;
            const Eigen::Matrix<double, 8, 8> *Q_snap = nullptr;
            NloptSolveConfig cfg;
            int nz = 0;
            int nt = 0;
            int n_col = 0;
            int n_con = 0;
            std::vector<double> u_grid;
            std::vector<Eigen::Matrix<double, 8, 1>> basis_v, basis_a, basis_j;

            static Eigen::Matrix<double, 8, 8> endpointMapInv(double T)
            {
                Eigen::Matrix<double, 8, 8> A = Eigen::Matrix<double, 8, 8>::Zero();
                const double invT = 1.0 / T;
                const double invT2 = invT * invT;
                const double invT3 = invT2 * invT;
                A(0, 0) = 1.0;
                A(1, 1) = invT;
                A(2, 2) = 2.0 * invT2;
                A(3, 3) = 6.0 * invT3;
                for (int j = 0; j < 8; ++j)
                {
                    A(4, j) = 1.0;
                    if (j >= 1)
                        A(5, j) = double(j) * invT;
                    if (j >= 2)
                        A(6, j) = double(j * (j - 1)) * invT2;
                    if (j >= 3)
                        A(7, j) = double(j * (j - 1) * (j - 2)) * invT3;
                }
                return A.inverse();
            }

            void unpack(const std::vector<double> &x, Eigen::VectorXd &z, std::vector<double> &T) const
            {
                z.resize(nz);
                for (int i = 0; i < nz; ++i)
                    z[i] = x[i];
                if (cfg.optimize_time)
                {
                    T.resize(nt);
                    for (int k = 0; k < nt; ++k)
                        T[k] = std::max(cfg.min_seg_t, x[nz + k]);
                }
                else
                {
                    T = *t_fixed;
                }
            }

            double computeObjective(const Eigen::VectorXd &z, const std::vector<double> &T) const
            {
                const Eigen::VectorXd d = (nz > 0) ? (*d0 + (*M) * z) : *d0;
                double snap = 0.0;
                double total_t = 0.0;
                for (int k = 0; k < nt; ++k)
                {
                    const double Tk = T[k];
                    total_t += Tk;
                    const Eigen::Matrix<double, 8, 8> Ainv = endpointMapInv(Tk);
                    Eigen::Matrix<double, 8, 3> dk;
                    for (int r = 0; r < 4; ++r)
                    {
                        for (int dim = 0; dim < 3; ++dim)
                        {
                            dk(r, dim) = d[12 * k + 3 * r + dim];
                            dk(4 + r, dim) = d[12 * (k + 1) + 3 * r + dim];
                        }
                    }
                    const Eigen::Matrix<double, 8, 3> c = Ainv * dk;
                    const double ws = 1.0 / std::pow(Tk, 7);
                    for (int dim = 0; dim < 3; ++dim)
                    {
                        const Eigen::Matrix<double, 8, 1> cd = c.col(dim);
                        snap += ws * (cd.transpose() * (*Q_snap) * cd).value();
                    }
                }
                return snap + cfg.gamma * total_t;
            }

            Eigen::VectorXd computeSnapGradZ(const Eigen::VectorXd &z, const std::vector<double> &T) const
            {
                const Eigen::VectorXd d = *d0 + (*M) * z;
                Eigen::VectorXd g_d = Eigen::VectorXd::Zero(d.size());
                for (int k = 0; k < nt; ++k)
                {
                    const double Tk = T[k];
                    const Eigen::Matrix<double, 8, 8> Ainv = endpointMapInv(Tk);
                    const double ws = 1.0 / std::pow(Tk, 7);
                    const Eigen::Matrix<double, 8, 8> Hk = 2.0 * ws * (Ainv.transpose() * (*Q_snap) * Ainv);
                    Eigen::Matrix<double, 8, 3> dk;
                    for (int r = 0; r < 4; ++r)
                    {
                        for (int dim = 0; dim < 3; ++dim)
                        {
                            dk(r, dim) = d[12 * k + 3 * r + dim];
                            dk(4 + r, dim) = d[12 * (k + 1) + 3 * r + dim];
                        }
                    }
                    const Eigen::Matrix<double, 8, 3> gk = Hk * dk;
                    for (int r = 0; r < 4; ++r)
                    {
                        for (int dim = 0; dim < 3; ++dim)
                        {
                            g_d[12 * k + 3 * r + dim] += gk(r, dim);
                            g_d[12 * (k + 1) + 3 * r + dim] += gk(4 + r, dim);
                        }
                    }
                }
                return M->transpose() * g_d;
            }
        };

        inline double objectiveFn(const std::vector<double> &x, std::vector<double> &grad, void *data)
        {
            const auto *ctx = static_cast<const NloptContext *>(data);
            Eigen::VectorXd z;
            std::vector<double> T;
            ctx->unpack(x, z, T);
            const double val = ctx->computeObjective(z, T);

            if (!grad.empty())
            {
                if (ctx->nz > 0)
                {
                    const Eigen::VectorXd gz = ctx->computeSnapGradZ(z, T);
                    for (int i = 0; i < ctx->nz; ++i)
                        grad[i] = gz[i];
                }
                if (ctx->cfg.optimize_time)
                {
                    for (int k = 0; k < ctx->nt; ++k)
                    {
                        const double t0 = T[k];
                        const double h = std::max(1e-5, 1e-5 * t0);
                        T[k] = t0 + h;
                        const double fp = ctx->computeObjective(z, T);
                        const double tm = std::max(1e-4, t0 - h);
                        T[k] = tm;
                        const double fm = ctx->computeObjective(z, T);
                        grad[ctx->nz + k] = (fp - fm) / (t0 + h - tm);
                        T[k] = t0;
                    }
                }
            }
            return val;
        }

        inline void constraintsFn(unsigned m, double *result, unsigned n, const double *x,
                                  double *grad, void *data)
        {
            (void)m;
            const auto *ctx = static_cast<const NloptContext *>(data);
            std::vector<double> xv(x, x + n);
            Eigen::VectorXd z;
            std::vector<double> T;
            ctx->unpack(xv, z, T);

            const Eigen::VectorXd d = (ctx->nz > 0) ? (*ctx->d0 + (*ctx->M) * z) : *ctx->d0;
            const double v2_lim = ctx->cfg.v_max * ctx->cfg.v_max;
            const double a2_lim = ctx->cfg.a_max * ctx->cfg.a_max;
            const double j2_lim = ctx->cfg.j_max * ctx->cfg.j_max;

            std::vector<Eigen::Matrix<double, 8, 8>> Ainv(ctx->nt);
            for (int k = 0; k < ctx->nt; ++k)
                Ainv[k] = NloptContext::endpointMapInv(T[k]);

            if (grad)
                std::fill(grad, grad + static_cast<size_t>(ctx->n_con) * n, 0.0);

            for (int k = 0; k < ctx->nt; ++k)
            {
                const double invT = 1.0 / T[k];
                const double invT2 = invT * invT;
                const double invT3 = invT2 * invT;
                Eigen::Matrix<double, 8, 3> dk;
                for (int r = 0; r < 4; ++r)
                {
                    for (int dim = 0; dim < 3; ++dim)
                    {
                        dk(r, dim) = d[12 * k + 3 * r + dim];
                        dk(4 + r, dim) = d[12 * (k + 1) + 3 * r + dim];
                    }
                }
                const Eigen::Matrix<double, 8, 3> c = Ainv[k] * dk;

                // Optional segment-local FD for T_k
                Eigen::Matrix<double, 8, 3> c1;
                double h = 0.0, invT1 = 0.0, invT1_2 = 0.0, invT1_3 = 0.0;
                if (grad && ctx->cfg.optimize_time)
                {
                    h = std::max(1e-5, 1e-5 * T[k]);
                    c1 = NloptContext::endpointMapInv(T[k] + h) * dk;
                    invT1 = 1.0 / (T[k] + h);
                    invT1_2 = invT1 * invT1;
                    invT1_3 = invT1_2 * invT1;
                }

                for (int s = 0; s < ctx->n_col; ++s)
                {
                    const Eigen::Vector3d v = invT * (c.transpose() * ctx->basis_v[s]);
                    const Eigen::Vector3d a = invT2 * (c.transpose() * ctx->basis_a[s]);
                    const Eigen::Vector3d jk = invT3 * (c.transpose() * ctx->basis_j[s]);
                    const int rv = (k * ctx->n_col + s) * 3;
                    const double v2 = v.squaredNorm();
                    const double a2 = a.squaredNorm();
                    const double j2 = jk.squaredNorm();
                    result[rv + 0] = v2 - v2_lim;
                    result[rv + 1] = a2 - a2_lim;
                    result[rv + 2] = j2 - j2_lim;

                    if (grad)
                    {
                        // Analytic gradient w.r.t. z_p
                        if (ctx->nz > 0)
                        {
                            const Eigen::Matrix<double, 8, 1> wv = invT * (Ainv[k].transpose() * ctx->basis_v[s]);
                            const Eigen::Matrix<double, 8, 1> wa = invT2 * (Ainv[k].transpose() * ctx->basis_a[s]);
                            const Eigen::Matrix<double, 8, 1> wj = invT3 * (Ainv[k].transpose() * ctx->basis_j[s]);
                            const Eigen::Vector3d v2g = 2.0 * v;
                            const Eigen::Vector3d a2g = 2.0 * a;
                            const Eigen::Vector3d j2g = 2.0 * jk;
                            for (int r = 0; r < 8; ++r)
                            {
                                const int knot = k + (r >= 4 ? 1 : 0);
                                const int ord = r & 3;
                                const int base_row = 12 * knot + 3 * ord;
                                for (int dim = 0; dim < 3; ++dim)
                                {
                                    const int row = base_row + dim;
                                    const double cv = v2g[dim] * wv[r];
                                    const double ca = a2g[dim] * wa[r];
                                    const double cj = j2g[dim] * wj[r];
                                    for (int col = 0; col < ctx->nz; ++col)
                                    {
                                        const double mv = (*ctx->M)(row, col);
                                        if (mv != 0.0)
                                        {
                                            grad[(rv + 0) * n + col] += cv * mv;
                                            grad[(rv + 1) * n + col] += ca * mv;
                                            grad[(rv + 2) * n + col] += cj * mv;
                                        }
                                    }
                                }
                            }
                        }
                        if (ctx->cfg.optimize_time)
                        {
                            const int col = ctx->nz + k;
                            const double v1_2 = (invT1 * (c1.transpose() * ctx->basis_v[s])).squaredNorm();
                            const double a1_2 = (invT1_2 * (c1.transpose() * ctx->basis_a[s])).squaredNorm();
                            const double j1_2 = (invT1_3 * (c1.transpose() * ctx->basis_j[s])).squaredNorm();
                            grad[(rv + 0) * n + col] = (v1_2 - v2) / h;
                            grad[(rv + 1) * n + col] = (a1_2 - a2) / h;
                            grad[(rv + 2) * n + col] = (j1_2 - j2) / h;
                        }
                    }
                }
            }
        }

        inline NloptSolveResult solveMinSnap(const Eigen::VectorXd &d0,
                                             const Eigen::MatrixXd &M,
                                             const Eigen::VectorXd &z_init,
                                             const std::vector<double> &t_init,
                                             const Eigen::Matrix<double, 8, 8> &Q_snap,
                                             const NloptSolveConfig &cfg)
        {
            NloptContext ctx;
            ctx.d0 = &d0;
            ctx.M = &M;
            ctx.t_fixed = &t_init;
            ctx.Q_snap = &Q_snap;
            ctx.cfg = cfg;
            ctx.nz = static_cast<int>(M.cols());
            ctx.nt = static_cast<int>(t_init.size());
            ctx.n_col = cfg.samples_per_seg + 2;
            ctx.n_con = ctx.nt * ctx.n_col * 3;
            ctx.u_grid.resize(ctx.n_col);
            ctx.u_grid[0] = 0.0;
            for (int s = 1; s + 1 < ctx.n_col; ++s)
                ctx.u_grid[s] = static_cast<double>(s) / static_cast<double>(ctx.n_col - 1);
            ctx.u_grid[ctx.n_col - 1] = 1.0;

            ctx.basis_v.resize(ctx.n_col);
            ctx.basis_a.resize(ctx.n_col);
            ctx.basis_j.resize(ctx.n_col);
            for (int s = 0; s < ctx.n_col; ++s)
            {
                const double u = ctx.u_grid[s];
                ctx.basis_v[s].setZero();
                ctx.basis_a[s].setZero();
                ctx.basis_j[s].setZero();
                for (int j = 0; j < 8; ++j)
                {
                    if (j >= 1)
                        ctx.basis_v[s][j] = double(j) * std::pow(u, j - 1);
                    if (j >= 2)
                        ctx.basis_a[s][j] = double(j * (j - 1)) * std::pow(u, j - 2);
                    if (j >= 3)
                        ctx.basis_j[s][j] = double(j * (j - 1) * (j - 2)) * std::pow(u, j - 3);
                }
            }

            const unsigned n_vars = static_cast<unsigned>(ctx.nz + (cfg.optimize_time ? ctx.nt : 0));
            if (n_vars == 0)
                return NloptSolveResult{};

            nlopt::opt opt(nlopt::LD_SLSQP, n_vars);
            std::vector<double> lb(n_vars, -1e4), ub(n_vars, 1e4), x(n_vars, 0.0);
            for (int i = 0; i < ctx.nz; ++i)
                x[i] = (i < z_init.size()) ? std::clamp(z_init[i], -1e3, 1e3) : 0.0;
            if (cfg.optimize_time)
            {
                for (int k = 0; k < ctx.nt; ++k)
                {
                    lb[ctx.nz + k] = cfg.min_seg_t;
                    ub[ctx.nz + k] = cfg.max_seg_t;
                    x[ctx.nz + k] = std::clamp(t_init[k], cfg.min_seg_t, cfg.max_seg_t);
                }
            }
            opt.set_lower_bounds(lb);
            opt.set_upper_bounds(ub);
            opt.set_min_objective(objectiveFn, &ctx);
            std::vector<double> tol(static_cast<size_t>(ctx.n_con), 1e-2);
            opt.add_inequality_mconstraint(constraintsFn, &ctx, tol);
            opt.set_maxeval(cfg.max_eval);
            opt.set_xtol_rel(cfg.xtol_rel);
            opt.set_ftol_rel(cfg.ftol_rel);

            NloptSolveResult res;
            double minf = 0.0;
            try
            {
                const nlopt::result status = opt.optimize(x, minf);
                res.success = (status > 0);
            }
            catch (...)
            {
                // SLSQP may throw roundoff_limited after making good progress; still check feasibility below.
                res.success = false;
            }

            // Check final constraint satisfaction before accepting.
            std::vector<double> g_end(static_cast<size_t>(ctx.n_con), 0.0);
            constraintsFn(static_cast<unsigned>(ctx.n_con), g_end.data(), n_vars, x.data(), nullptr, &ctx);
            bool feas = true;
            for (int i = 0; i < ctx.n_con; i += 3)
            {
                if (g_end[i + 0] > 0.1 * cfg.v_max * cfg.v_max ||
                    g_end[i + 1] > 0.1 * cfg.a_max * cfg.a_max ||
                    g_end[i + 2] > 0.1 * cfg.j_max * cfg.j_max)
                {
                    feas = false;
                    break;
                }
            }
            if (res.success || feas)
            {
                res.success = true;
                ctx.unpack(x, res.z_p, res.durations);
                res.objective = minf;
            }
            return res;
        }
#endif
    } // namespace nlopt_opt
} // namespace ps
