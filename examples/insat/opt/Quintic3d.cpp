#include <planners/insat/opt/QuinticPath.hpp>
#include <iostream>

int main()
{
    // Fly over a wall at x = 25, climbing to C before descending to G.
    MatDf prefix(3, 2);
    prefix << 0, 25,
              0, 10,
              2, 15;
    const std::vector<double> goal{50, 20, 2};
    ps::QuinticPath<3> path(prefix, goal);
    MatDf samples;
    Eigen::Index via;
    auto clear = [](const MatDf& points) {
        for (Eigen::Index i = 0; i < points.cols(); ++i)
            if (std::abs(points(0, i) - 25) <= 2 && points(2, i) <= 12)
                return false;
        return true;
    };
    if (!path.sample(clear, samples, via) || !samples.allFinite() ||
        samples.col(0) != prefix.col(0) || samples.col(via) != prefix.col(1) ||
        samples.rightCols(1) != Eigen::Map<const Eigen::Vector3d>(goal.data()))
        return 1;
    std::cout << "x,y,z\n";
    for (Eigen::Index i = 0; i < samples.cols(); ++i)
        std::cout << samples(0, i) << ',' << samples(1, i) << ',' << samples(2, i) << '\n';
}
