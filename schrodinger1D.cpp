#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <iostream>
#include <fstream>
#include <cmath>
#include <matplot/matplot.h>

using Eigen::MatrixXd;
using namespace matplot;

std::ofstream outfile("output.txt");

const double xmax = 10, xmin = -10, hbar = 1, m = 1, omega = 1;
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

Eigen::VectorXd RQI(MatrixXd H)
{
    int N = H.rows();
    int num_eigs = 50;
    const double dx = ((xmax - xmin) / (N - 1));
    Eigen::VectorXd eigenvalues(num_eigs);
    Eigen::MatrixXd eigenvectors(N, num_eigs);
    Eigen::MatrixXd I = Eigen::MatrixXd::Identity(N, N);

    const double tol = 1e-12;
    const int max_iter = 100;

    for (int n = 0; n < num_eigs; ++n)
    {
        // Initial shift guess based on analytical energies
        double mu = (n + 0.5) * hbar * omega;

        // Initial normalized vector
        Eigen::VectorXd v = Eigen::VectorXd::Unit(N, (int)(N/2));
        for (int i = 0; i < N; ++i)
        {
            const double x = xmin + dx * i;
            v(i) = (pow(x, n)) * std::exp(-0.5*x * x);  // e^(-x²)
        }
        for (int j = 0; j < n; ++j)
            v -= eigenvectors.col(j).dot(v) * eigenvectors.col(j);
        v.normalize();

        for (int iter = 0; iter < max_iter; ++iter)
        {
            Eigen::VectorXd w = (H - mu * I).colPivHouseholderQr().solve(v);
            for (int j = 0; j < n; ++j)
                w -= eigenvectors.col(j).dot(w) * eigenvectors.col(j);
            v = w.normalized();

            // Update Rayleigh quotient
            double mu_new = v.transpose() * H * v;

            if (std::abs(mu_new - mu) < tol)
            {
                mu = mu_new;
                break;
            }
            mu = mu_new;
        }
        eigenvalues(n) = mu;
        eigenvectors.col(n) = v;
    }

    return eigenvalues;
}

Eigen::VectorXd getEigen(int N)
{
    outfile << std::endl
            << "N=" << N << std::endl;

    Eigen::MatrixXd H = buildHamiltonian(N);

    Eigen::VectorXd evalue = RQI(H);

    outfile << evalue << std::endl;

    return evalue;
}

int main()
{
    if (!outfile.is_open())
    {
        std::cerr << "Error opening output file." << std::endl;
        return 1;
    }

    int i = 100;
    while (i <= 100)
    {
        getEigen(i);
        i += 100;
    }

    outfile.close();
    return 0;
}