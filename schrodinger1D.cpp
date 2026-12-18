//
// For each grid size N the program computes the lowest 50 eigenvalues of the
// discretized Hamiltonian two independent ways:
//   1. Library: Eigen::SelfAdjointEigenSolver          -> output.txt
//   2. Rayleigh Quotient Iteration (RQI, our own code) -> output_rqi.txt
// and compares them automatically (see compare()).
//
// Usage:
//   ./schrodinger1D          prompts for N (>= 50); enter 0 for N = 100..1000
//   ./schrodinger1D 500      runs N = 500
//   ./schrodinger1D all      runs N = 100, 200, ..., 1000
 
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
 
using Eigen::MatrixXd;
using Eigen::VectorXd;
 
const double xmax = 10, xmin = -10, hbar = 1, m = 1, omega = 1;
const int num_eigs = 50;
 
// An RQI eigenvalue counts as matching the library eigenvalue of the same
// index if they differ by less than this.
const double match_tol = 1e-8;
 
double V(double x)
{
    return m * omega * omega * x * x / 2;
}
 
MatrixXd buildHamiltonian(int N)
{
    // choice of x limits are completely arbitrary at this point
    const double dx = ((xmax - xmin) / (N - 1));
    double a = (-1 * hbar * hbar) / (2 * m * dx * dx);
    Eigen::MatrixXd H(N, N);
    for (int i = 0; i < N; i++)
    {
        for (int j = 0; j < N; j++)
        {
            double x = (xmin + dx * i);
            if (i == j)
            {
                H(i, j) = V(x) - (2 * a);
            }
            else if (i == j + 1 || i == j - 1)
            {
                H(i, j) = a;
            }
            else
            {
                H(i, j) = 0;
            }
        }
    }
    return H;
}
 
// Independent reference: all eigenvalues of the symmetric matrix H from
// Eigen's direct solver, returned in ascending order. Keep the lowest
// num_eigs.
VectorXd libraryEigenvalues(const MatrixXd &H)
{
    Eigen::SelfAdjointEigenSolver<MatrixXd> es(H, Eigen::EigenvaluesOnly);
    if (es.info() != Eigen::Success)
        throw std::runtime_error("SelfAdjointEigenSolver failed to converge");
    return es.eigenvalues().head(num_eigs);
}
 
// Rayleigh Quotient Iteration for the lowest num_eigs eigenpairs of H.
//
// Near convergence H - mu*I is numerically singular. Two choices keep the
// iteration safe:
//   - partial-pivot LU for the solve (column-pivot QR can treat the nearly
//     singular matrix as rank deficient and return a vector that is not the
//     eigenvector, which sent the iteration to a different state);
//   - stopping on the residual ||Hv - mu v|| before taking another solve.
// The shift for state n is extrapolated from the two previous computed
// eigenvalues, since the discrete levels sit below n + 1/2 by an amount that
// grows with n.
Eigen::VectorXd RQI(const MatrixXd &H)
{
    int N = H.rows();
    const double dx = ((xmax - xmin) / (N - 1));
    Eigen::VectorXd eigenvalues(num_eigs);
    Eigen::MatrixXd eigenvectors(N, num_eigs);
    Eigen::MatrixXd I = Eigen::MatrixXd::Identity(N, N);
 
    const double resid_tol = 1e-10;
    const int max_iter = 100;
 
    for (int n = 0; n < num_eigs; ++n)
    {
        // Initial shift
        double mu = (n + 0.5) * hbar * omega;
        if (n == 1)
            mu = eigenvalues(0) + hbar * omega;
        else if (n >= 2)
            mu = 2 * eigenvalues(n - 1) - eigenvalues(n - 2);
 
        // Initial normalized vector: x^n e^(-x^2/2), made orthogonal to the
        // eigenvectors already found
        Eigen::VectorXd v = Eigen::VectorXd::Unit(N, (int)(N / 2));
        for (int i = 0; i < N; ++i)
        {
            const double x = xmin + dx * i;
            v(i) = (pow(x, n)) * std::exp(-0.5 * x * x);
        }
        for (int j = 0; j < n; ++j)
            v -= eigenvectors.col(j).dot(v) * eigenvectors.col(j);
        v.normalize();
 
        for (int iter = 0; iter < max_iter; ++iter)
        {
            Eigen::VectorXd w = (H - mu * I).partialPivLu().solve(v);
            for (int j = 0; j < n; ++j)
                w -= eigenvectors.col(j).dot(w) * eigenvectors.col(j);
            v = w.normalized();
 
            // Update Rayleigh quotient
            mu = v.transpose() * H * v;
 
            if ((H * v - mu * v).norm() < resid_tol)
                break;
        }
        eigenvalues(n) = mu;
        eigenvectors.col(n) = v;
    }
 
    return eigenvalues;
}
 
// Automatic comparison of RQI against the library solver.
struct Comparison
{
    int N;
    double max_err_sorted; // max_n |sort(rqi)[n] - lib[n]|
    int first_misplaced;   // first n with |rqi[n] - lib[n]| > match_tol, or -1
    int num_misplaced;     // how many n have |rqi[n] - lib[n]| > match_tol
};
 
Comparison compare(int N, const VectorXd &rqi, const VectorXd &lib)
{
    Comparison c;
    c.N = N;
 
    // Is the SET of eigenvalues right, ignoring the order RQI returned them?
    std::vector<double> sorted(rqi.data(), rqi.data() + rqi.size());
    std::sort(sorted.begin(), sorted.end());
    c.max_err_sorted = 0;
    for (int n = 0; n < num_eigs; ++n)
        c.max_err_sorted = std::max(c.max_err_sorted, std::abs(sorted[n] - lib(n)));
 
    // Is each state n in the right PLACE (file order)?
    c.first_misplaced = -1;
    c.num_misplaced = 0;
    for (int n = 0; n < num_eigs; ++n)
    {
        if (std::abs(rqi(n) - lib(n)) > match_tol)
        {
            if (c.first_misplaced < 0)
                c.first_misplaced = n;
            ++c.num_misplaced;
        }
    }
    return c;
}
 
void printComparison(const Comparison &c)
{
    std::cout << std::scientific << std::setprecision(2)
              << "N=" << std::setw(4) << c.N
              << "  max|sorted RQI - library| = " << c.max_err_sorted
              << "  first misplaced n = ";
    if (c.first_misplaced < 0)
        std::cout << "none";
    else
        std::cout << c.first_misplaced;
    std::cout << "  misplaced states = " << c.num_misplaced << "/" << num_eigs
              << std::endl;
}
 
void runOne(int N, std::ofstream &libfile, std::ofstream &rqifile)
{
    MatrixXd H = buildHamiltonian(N);
 
    VectorXd lib = libraryEigenvalues(H);
    VectorXd rqi = RQI(H);
 
    libfile << std::endl << "N=" << N << std::endl << lib << std::endl;
    rqifile << std::endl << "N=" << N << std::endl << rqi << std::endl;
 
    printComparison(compare(N, rqi, lib));
}
 
int main(int argc, char **argv)
{
    std::ofstream libfile("output.txt");
    std::ofstream rqifile("output_rqi.txt");
    if (!libfile.is_open() || !rqifile.is_open())
    {
        std::cerr << "Error opening output files." << std::endl;
        return 1;
    }
    // Full double precision in the files (the default is only 6 digits, which
    // would hide everything below ~1e-6 when plotting RQI vs. library).
    libfile << std::setprecision(17);
    rqifile << std::setprecision(17);
 
    std::vector<int> Ns;
    std::string arg;
    if (argc > 1)
    {
        arg = argv[1];
    }
    else
    {
        std::cout << "Enter number of grid points N (at least 50), "
                     "or 0 for N = 100..1000: ";
        if (!(std::cin >> arg))
        {
            std::cerr << "No input." << std::endl;
            return 1;
        }
    }
 
    if (arg == "all" || arg == "0")
    {
        for (int N = 100; N <= 1000; N += 100)
            Ns.push_back(N);
    }
    else
    {
        int N;
        try
        {
            N = std::stoi(arg);
        }
        catch (...)
        {
            std::cerr << "Invalid input. N must be an integer >= 50." << std::endl;
            return 1;
        }
        if (N < num_eigs)
        {
            std::cerr << "Invalid input. N must be an integer >= 50." << std::endl;
            return 1;
        }
        Ns.push_back(N);
    }
 
    for (int N : Ns)
        runOne(N, libfile, rqifile);
 
    std::cout << "Library -> output.txt, RQI -> output_rqi.txt" << std::endl;
    return 0;
}