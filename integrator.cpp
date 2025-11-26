#include "integrator.h"
#include <iostream>
#include <iomanip>
#include <vector>
#include <functional>
#include <cmath>

using namespace std;

Integrator::Integrator() {}

double Integrator::simpson(function<double(double)> f, double a, double b, int n_segments) {
    if (n_segments % 2 != 0) n_segments++;
    
    double h = (b - a) / n_segments;
    double result = f(a) + f(b);
    
    for (int i = 1; i < n_segments; i += 2) {
        result += 4.0 * f(a + i * h);
    }
    
    for (int i = 2; i < n_segments; i += 2) {
        result += 2.0 * f(a + i * h);
    }
    
    return result * h / 3.0;
}

void Integrator::get_gauss_legendre_points(int n, vector<double>& nodes, vector<double>& weights) {
    nodes.clear(); weights.clear();
    
    if (n == 2) {
        nodes = {-0.5773502691896257, 0.5773502691896257};
        weights = {1.0, 1.0};
    }
    else if (n == 3) {
        nodes = {-0.7745966692414834, 0.0, 0.7745966692414834};
        weights = {0.5555555555555556, 0.8888888888888888, 0.5555555555555556};
    }
    else if (n == 4) {
        nodes = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
        weights = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
    }
}

double Integrator::gauss_legendre(function<double(double)> f, double a, double b, int n_points) {
    vector<double> nodes, weights;
    get_gauss_legendre_points(n_points, nodes, weights);
    
    double result = 0.0;
    for (int i = 0; i < n_points; i++) {
        double x = 0.5 * (b - a) * nodes[i] + 0.5 * (a + b);
        result += weights[i] * f(x);
    }
    
    return result * 0.5 * (b - a);
}

double Integrator::composite_gauss(function<double(double)> f, double a, double b, int n_segments, int n_points) {
    double h = (b - a) / n_segments;
    double result = 0.0;
    
    for (int i = 0; i < n_segments; i++) {
        double seg_a = a + i * h;
        double seg_b = a + (i + 1) * h;
        result += gauss_legendre(f, seg_a, seg_b, n_points);
    }
    
    return result;
}

double phi(double x) {
    return sin(x) + 1.0;
}

double analytic_integral(double a, double b) {
    auto antiderivative = [](double x) { return -cos(x) + x; };
    return antiderivative(b) - antiderivative(a);
}