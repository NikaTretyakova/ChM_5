#ifndef INTEGRATOR_H
#define INTEGRATOR_H

#include <vector>
#include <functional>
#include <cmath>

class Integrator {
public:
    Integrator();

    double simpson(std::function<double(double)> f, double a, double b, int n_segments);
    double gauss_legendre(std::function<double(double)> f, double a, double b, int n_points = 3);
    double composite_gauss(std::function<double(double)> f, double a, double b, int n_segments, int n_points = 3);

private:
    void get_gauss_legendre_points(int n, std::vector<double>& nodes, std::vector<double>& weights);
};

double analytic_integral(double a, double b);
double phi(double x);
void evaluate_integration_methods(double a, double b, double I_star);

#endif