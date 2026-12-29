#pragma once

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <mutex>
#include <vector>

#ifdef HAVE_IPOPT
#ifndef HAVE_CSTDDEF
#define HAVE_CSTDDEF
#endif
#include <coin/IpIpoptApplication.hpp>
#include <coin/IpTNLP.hpp>
#endif

namespace ps
{
    namespace ipopt_opt
    {
        struct IpoptSolveConfig
        {
            bool optimize_time = false; // true: joint NLP (z_p + T), false: fixed T (HOP + IPOPT)
            double gamma = 0.0;
            double v_max = 10.0;
            double a_max = 6.0;
            double j_max = 20.0;
            double min_seg_t = 0.1;
            double max_seg_t = 20.0;
            int max_iter = 80;
            double tol = 1e-2;
            int samples_per_seg = 4; // interior collocation samples u in (0, 1)
        };

        struct IpoptSolveResult
        {
            bool success = false;
            int status_code = -1;
            Eigen::VectorXd z_p;
            std::vector<double> durations;
            double objective = 0.0;
            int iterations = 0;
        };

        inline bool isAvailable()
        {
#ifdef HAVE_IPOPT
            return true;
#else
            return false;
#endif
        }

#ifdef HAVE_IPOPT
        // Joint / fixed-time degree-7 Minimum-Snap NLP solved with COIN-OR IPOPT.
        // Parameterization matches MinSnapPath exactly:
        //   d = d0 + M * z_p   (size 4*3*n, ordered [p, v, a, j] per knot)
        // Guarantees exact C^3 continuity, fixed positions, endpoint velocities, and
        // prescribed window accelerations / normal velocities by construction.
        class MinSnapTNLP : public Ipopt::TNLP
        {
        public:
            MinSnapTNLP(const Eigen::VectorXd &d0,
                        const Eigen::MatrixXd &M,
                        const Eigen::VectorXd &z_init,
                        const std::vector<double> &t_init,
                        const Eigen::Matrix<double, 8, 8> &Q_snap,
                        const IpoptSolveConfig &cfg)
                : d0_(d0),
                  M_(M),
                  z_init_(z_init),
                  t_init_(t_init),
                  Q_snap_(Q_snap),
                  cfg_(cfg),
                  nz_(static_cast<int>(M.cols())),
                  nt_(static_cast<int>(t_init.size())),
                  n_vars_(nz_ + (cfg.optimize_time ? nt_ : 0)),
                  n_col_(cfg.samples_per_seg + 2), // u = 0, interior..., 1
                  n_con_(nt_ * n_col_ * 3),        // ||v||^2, ||a||^2, ||j||^2 per sample
                  best_z_(z_init),
                  best_t_(t_init)
            {
                u_grid_.resize(n_col_);
                u_grid_[0] = 0.0;
                for (int s = 1; s + 1 < n_col_; ++s)
                    u_grid_[s] = static_cast<double>(s) / static_cast<double>(n_col_ - 1);
                u_grid_[n_col_ - 1] = 1.0;

                // Precompute normalized polynomial basis rows for order 0..3 at each u.
                // Note: true derivative scales by T^(-order).
                basis_v_.resize(n_col_);
                basis_a_.resize(n_col_);
                basis_j_.resize(n_col_);
                for (int s = 0; s < n_col_; ++s)
                {
                    const double u = u_grid_[s];
                    basis_v_[s].setZero();
                    basis_a_[s].setZero();
                    basis_j_[s].setZero();
                    for (int j = 0; j < 8; ++j)
                    {
                        if (j >= 1)
                            basis_v_[s][j] = double(j) * std::pow(u, j - 1);
                        if (j >= 2)
                            basis_a_[s][j] = double(j * (j - 1)) * std::pow(u, j - 2);
                        if (j >= 3)
                            basis_j_[s][j] = double(j * (j - 1) * (j - 2)) * std::pow(u, j - 3);
                    }
                }
            }

            const IpoptSolveResult &result() const { return result_; }

            bool get_nlp_info(Ipopt::Index &n, Ipopt::Index &m, Ipopt::Index &nnz_jac_g,
                              Ipopt::Index &nnz_h_lag, IndexStyleEnum &index_style) override
            {
                n = n_vars_;
                m = n_con_;
                nnz_jac_g = n_con_ * n_vars_; // dense Jacobian (small n_vars)
                nnz_h_lag = 0;                // limited-memory BFGS
                index_style = TNLP::C_STYLE;
                return true;
            }

            bool get_bounds_info(Ipopt::Index n, Ipopt::Number *x_l, Ipopt::Number *x_u,
                                 Ipopt::Index m, Ipopt::Number *g_l, Ipopt::Number *g_u) override
            {
                (void)n;
                (void)m;
                for (int i = 0; i < nz_; ++i)
                {
                    x_l[i] = -1e4;
                    x_u[i] = 1e4;
                }
                if (cfg_.optimize_time)
                {
                    for (int k = 0; k < nt_; ++k)
                    {
                        x_l[nz_ + k] = cfg_.min_seg_t;
                        x_u[nz_ + k] = cfg_.max_seg_t;
                    }
                }
                for (int i = 0; i < n_con_; i += 3)
                {
                    g_l[i + 0] = -1e19;
                    g_u[i + 0] = cfg_.v_max * cfg_.v_max;
                    g_l[i + 1] = -1e19;
                    g_u[i + 1] = cfg_.a_max * cfg_.a_max;
                    g_l[i + 2] = -1e19;
                    g_u[i + 2] = cfg_.j_max * cfg_.j_max;
                }
                return true;
            }

            bool get_starting_point(Ipopt::Index n, bool init_x, Ipopt::Number *x,
                                    bool init_z, Ipopt::Number *z_L, Ipopt::Number *z_U,
                                    Ipopt::Index m, bool init_lambda, Ipopt::Number *lambda) override
            {
                (void)n;
                (void)init_z;
                (void)z_L;
                (void)z_U;
                (void)m;
                (void)init_lambda;
                (void)lambda;
                if (init_x)
                {
                    for (int i = 0; i < nz_; ++i)
                        x[i] = (i < z_init_.size()) ? z_init_[i] : 0.0;
                    if (cfg_.optimize_time)
                    {
                        for (int k = 0; k < nt_; ++k)
                            x[nz_ + k] = std::clamp(t_init_[k], cfg_.min_seg_t, cfg_.max_seg_t);
                    }
                }
                return true;
            }

            bool eval_f(Ipopt::Index n, const Ipopt::Number *x, bool new_x,
                        Ipopt::Number &obj_value) override
            {
                (void)n;
                (void)new_x;
                Eigen::VectorXd z;
                std::vector<double> T;
                unpack(x, z, T);
                obj_value = computeObjective(z, T);
                return std::isfinite(obj_value);
            }

            bool eval_grad_f(Ipopt::Index n, const Ipopt::Number *x, bool new_x,
                             Ipopt::Number *grad_f) override
            {
                (void)n;
                (void)new_x;
                Eigen::VectorXd z;
                std::vector<double> T;
                unpack(x, z, T);

                // Analytic gradient w.r.t. z_p
                if (nz_ > 0)
                {
                    const Eigen::VectorXd g_z = computeSnapGradZ(z, T);
                    for (int i = 0; i < nz_; ++i)
                        grad_f[i] = g_z[i];
                }
                // Central finite-difference gradient w.r.t. T_k (fast for small nt_)
                if (cfg_.optimize_time)
                {
                    for (int k = 0; k < nt_; ++k)
                    {
                        const double h = std::max(1e-5, 1e-5 * T[k]);
                        const double t0 = T[k];
                        T[k] = t0 + h;
                        const double fp = computeObjective(z, T);
                        T[k] = std::max(1e-4, t0 - h);
                        const double fm = computeObjective(z, T);
                        grad_f[nz_ + k] = (fp - fm) / (t0 + h - std::max(1e-4, t0 - h));
                        T[k] = t0;
                    }
                }
                return true;
            }

            bool eval_g(Ipopt::Index n, const Ipopt::Number *x, bool new_x,
                        Ipopt::Index m, Ipopt::Number *g) override
            {
                (void)n;
                (void)new_x;
                (void)m;
                Eigen::VectorXd z;
                std::vector<double> T;
                unpack(x, z, T);
                computeConstraints(z, T, g);
                return true;
            }

            bool eval_jac_g(Ipopt::Index n, const Ipopt::Number *x, bool new_x,
                            Ipopt::Index m, Ipopt::Index nele_jac, Ipopt::Index *iRow,
                            Ipopt::Index *jCol, Ipopt::Number *values) override
            {
                (void)n;
                (void)new_x;
                (void)m;
                (void)nele_jac;
                if (values == nullptr)
                {
                    Ipopt::Index idx = 0;
                    for (int r = 0; r < n_con_; ++r)
                        for (int c = 0; c < n_vars_; ++c, ++idx)
                        {
                            iRow[idx] = r;
                            jCol[idx] = c;
                        }
                    return true;
                }

                Eigen::VectorXd z;
                std::vector<double> T;
                unpack(x, z, T);

                std::vector<Eigen::Matrix<double, 8, 8>> Ainv(nt_);
                for (int k = 0; k < nt_; ++k)
                    Ainv[k] = endpointMapInv(T[k]);

                // Zero out dense Jacobian first (each constraint row only depends on 2 adjacent knots!).
                std::fill(values, values + static_cast<size_t>(n_con_) * n_vars_, 0.0);

                // Analytic Jacobian w.r.t. z_p (exact and ~50x faster than FD).
                const Eigen::VectorXd d = (nz_ > 0) ? (d0_ + M_ * z) : d0_;
                for (int k = 0; k < nt_; ++k)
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
                    for (int s = 0; s < n_col_; ++s)
                    {
                        const Eigen::Matrix<double, 8, 1> wv = invT * (Ainv[k].transpose() * basis_v_[s]);
                        const Eigen::Matrix<double, 8, 1> wa = invT2 * (Ainv[k].transpose() * basis_a_[s]);
                        const Eigen::Matrix<double, 8, 1> wj = invT3 * (Ainv[k].transpose() * basis_j_[s]);
                        const Eigen::Vector3d v = 2.0 * invT * (c.transpose() * basis_v_[s]);
                        const Eigen::Vector3d a = 2.0 * invT2 * (c.transpose() * basis_a_[s]);
                        const Eigen::Vector3d jk = 2.0 * invT3 * (c.transpose() * basis_j_[s]);

                        const int rv = (k * n_col_ + s) * 3;
                        const int ra = rv + 1;
                        const int rj = rv + 2;

                        // d(||q||^2) / dz = sum_{r=0..7, dim=0..2} (2*q[dim]*w[r]) * M(row(r,dim), :)
                        for (int r = 0; r < 8; ++r)
                        {
                            const int knot = k + (r >= 4 ? 1 : 0);
                            const int ord = r & 3;
                            const int base_row = 12 * knot + 3 * ord;
                            for (int dim = 0; dim < 3; ++dim)
                            {
                                const int row = base_row + dim;
                                const double cv = v[dim] * wv[r];
                                const double ca = a[dim] * wa[r];
                                const double cj = jk[dim] * wj[r];
                                for (int col = 0; col < nz_; ++col)
                                {
                                    const double mv = M_(row, col);
                                    if (mv != 0.0)
                                    {
                                        values[rv * n_vars_ + col] += cv * mv;
                                        values[ra * n_vars_ + col] += ca * mv;
                                        values[rj * n_vars_ + col] += cj * mv;
                                    }
                                }
                            }
                        }
                    }
                }

                // Columns for T_k (only segment k depends on T_k -> O(1) work per segment!).
                if (cfg_.optimize_time)
                {
                    for (int k = 0; k < nt_; ++k)
                    {
                        const double t0 = T[k];
                        const double h = std::max(1e-5, 1e-5 * t0);
                        const double t1 = t0 + h;
                        const Eigen::Matrix<double, 8, 8> Ainv1 = endpointMapInv(t1);
                        Eigen::Matrix<double, 8, 3> dk;
                        for (int r = 0; r < 4; ++r)
                        {
                            for (int dim = 0; dim < 3; ++dim)
                            {
                                dk(r, dim) = d[12 * k + 3 * r + dim];
                                dk(4 + r, dim) = d[12 * (k + 1) + 3 * r + dim];
                            }
                        }
                        const Eigen::Matrix<double, 8, 3> c0 = Ainv[k] * dk;
                        const Eigen::Matrix<double, 8, 3> c1 = Ainv1 * dk;
                        const double invT0 = 1.0 / t0, invT0_2 = invT0 * invT0, invT0_3 = invT0_2 * invT0;
                        const double invT1 = 1.0 / t1, invT1_2 = invT1 * invT1, invT1_3 = invT1_2 * invT1;
                        const int col = nz_ + k;
                        for (int s = 0; s < n_col_; ++s)
                        {
                            const int rv = (k * n_col_ + s) * 3;
                            const double v0 = (invT0 * (c0.transpose() * basis_v_[s])).squaredNorm();
                            const double a0 = (invT0_2 * (c0.transpose() * basis_a_[s])).squaredNorm();
                            const double j0 = (invT0_3 * (c0.transpose() * basis_j_[s])).squaredNorm();
                            const double v1 = (invT1 * (c1.transpose() * basis_v_[s])).squaredNorm();
                            const double a1 = (invT1_2 * (c1.transpose() * basis_a_[s])).squaredNorm();
                            const double j1 = (invT1_3 * (c1.transpose() * basis_j_[s])).squaredNorm();
                            values[(rv + 0) * n_vars_ + col] = (v1 - v0) / h;
                            values[(rv + 1) * n_vars_ + col] = (a1 - a0) / h;
                            values[(rv + 2) * n_vars_ + col] = (j1 - j0) / h;
                        }
                    }
                }
                return true;
            }

            void finalize_solution(Ipopt::SolverReturn status,
                                   Ipopt::Index n, const Ipopt::Number *x,
                                   const Ipopt::Number *z_L, const Ipopt::Number *z_U,
                                   Ipopt::Index m, const Ipopt::Number *g,
                                   const Ipopt::Number *lambda, Ipopt::Number obj_value,
                                   const Ipopt::IpoptData *ip_data,
                                   Ipopt::IpoptCalculatedQuantities *ip_cq) override
            {
                (void)n;
                (void)z_L;
                (void)z_U;
                (void)m;
                (void)g;
                (void)lambda;
                (void)ip_data;
                (void)ip_cq;
                result_.status_code = static_cast<int>(status);
                result_.success = (status == Ipopt::SUCCESS ||
                                   status == Ipopt::STOP_AT_ACCEPTABLE_POINT ||
                                   status == Ipopt::FEASIBLE_POINT_FOUND);
                if (!result_.success)
                {
                    // Check if the iterate is at least nearly feasible (within 5%).
                    bool near_feas = true;
                    for (int i = 0; i < n_con_; i += 3)
                    {
                        if (g[i + 0] > 1.1 * cfg_.v_max * cfg_.v_max ||
                            g[i + 1] > 1.1 * cfg_.a_max * cfg_.a_max ||
                            g[i + 2] > 1.1 * cfg_.j_max * cfg_.j_max)
                        {
                            near_feas = false;
                            break;
                        }
                    }
                    if (near_feas && status == Ipopt::MAXITER_EXCEEDED)
                        result_.success = true;
                }
                unpack(x, result_.z_p, result_.durations);
                result_.objective = obj_value;
            }

        private:
            Eigen::VectorXd d0_;
            Eigen::MatrixXd M_;
            Eigen::VectorXd z_init_;
            std::vector<double> t_init_;
            Eigen::Matrix<double, 8, 8> Q_snap_;
            IpoptSolveConfig cfg_;
            int nz_ = 0;
            int nt_ = 0;
            int n_vars_ = 0;
            int n_col_ = 0;
            int n_con_ = 0;
            std::vector<double> u_grid_;
            std::vector<Eigen::Matrix<double, 8, 1>> basis_v_, basis_a_, basis_j_;
            Eigen::VectorXd best_z_;
            std::vector<double> best_t_;
            IpoptSolveResult result_;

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

            void unpack(const Ipopt::Number *x, Eigen::VectorXd &z, std::vector<double> &T) const
            {
                z.resize(nz_);
                for (int i = 0; i < nz_; ++i)
                    z[i] = x[i];
                if (cfg_.optimize_time)
                {
                    T.resize(nt_);
                    for (int k = 0; k < nt_; ++k)
                        T[k] = std::max(1e-4, x[nz_ + k]);
                }
                else
                {
                    T = t_init_;
                }
            }

            double computeObjective(const Eigen::VectorXd &z, const std::vector<double> &T) const
            {
                const Eigen::VectorXd d = (nz_ > 0) ? (d0_ + M_ * z) : d0_;
                double snap = 0.0;
                double total_t = 0.0;
                for (int k = 0; k < nt_; ++k)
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
                        snap += ws * (cd.transpose() * Q_snap_ * cd).value();
                    }
                }
                return snap + cfg_.gamma * total_t;
            }

            Eigen::VectorXd computeSnapGradZ(const Eigen::VectorXd &z, const std::vector<double> &T) const
            {
                const Eigen::VectorXd d = d0_ + M_ * z;
                Eigen::VectorXd g_d = Eigen::VectorXd::Zero(d.size());
                for (int k = 0; k < nt_; ++k)
                {
                    const double Tk = T[k];
                    const Eigen::Matrix<double, 8, 8> Ainv = endpointMapInv(Tk);
                    const double ws = 1.0 / std::pow(Tk, 7);
                    const Eigen::Matrix<double, 8, 8> Hk = 2.0 * ws * (Ainv.transpose() * Q_snap_ * Ainv);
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
                return M_.transpose() * g_d;
            }

            void computeConstraints(const Eigen::VectorXd &z, const std::vector<double> &T,
                                    double *g) const
            {
                const Eigen::VectorXd d = (nz_ > 0) ? (d0_ + M_ * z) : d0_;
                int idx = 0;
                for (int k = 0; k < nt_; ++k)
                {
                    const double Tk = T[k];
                    const double invT = 1.0 / Tk;
                    const double invT2 = invT * invT;
                    const double invT3 = invT2 * invT;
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
                    for (int s = 0; s < n_col_; ++s)
                    {
                        const Eigen::Vector3d v = invT * (c.transpose() * basis_v_[s]);
                        const Eigen::Vector3d a = invT2 * (c.transpose() * basis_a_[s]);
                        const Eigen::Vector3d jk = invT3 * (c.transpose() * basis_j_[s]);
                        g[idx++] = v.squaredNorm();
                        g[idx++] = a.squaredNorm();
                        g[idx++] = jk.squaredNorm();
                    }
                }
            }
        };

        inline IpoptSolveResult solveMinSnap(const Eigen::VectorXd &d0,
                                             const Eigen::MatrixXd &M,
                                             const Eigen::VectorXd &z_init,
                                             const std::vector<double> &t_init,
                                             const Eigen::Matrix<double, 8, 8> &Q_snap,
                                             const IpoptSolveConfig &cfg)
        {
            // Ubuntu's COIN-OR IPOPT links Fortran MUMPS, which is not thread-safe.
            static std::mutex mumps_mutex;
            std::lock_guard<std::mutex> lock(mumps_mutex);

            Ipopt::SmartPtr<MinSnapTNLP> nlp = new MinSnapTNLP(d0, M, z_init, t_init, Q_snap, cfg);
            Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();
            app->Options()->SetIntegerValue("print_level", 0);
            app->Options()->SetStringValue("sb", "yes");
            app->Options()->SetNumericValue("tol", cfg.tol);
            app->Options()->SetNumericValue("acceptable_tol", 5e-2);
            app->Options()->SetIntegerValue("acceptable_iter", 5);
            app->Options()->SetIntegerValue("max_iter", cfg.max_iter);
            app->Options()->SetStringValue("nlp_scaling_method", "gradient-based");
            app->Options()->SetStringValue("hessian_approximation", "limited-memory");
            app->Options()->SetStringValue("mu_strategy", "adaptive");
            if (app->Initialize() != Ipopt::Solve_Succeeded)
                return IpoptSolveResult{};
            app->OptimizeTNLP(nlp);
            return nlp->result();
        }
#endif
    } // namespace ipopt_opt
} // namespace ps
