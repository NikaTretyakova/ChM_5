#include "integrator.h"
#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <string>
#include <Windows.h>

using namespace std;

struct MethodResults {
    vector<double> I_h;
    vector<double> errors;
    vector<double> h_values; 
    string name;
};

void evaluate_integration_methods(double a, double b, double I_star) {
    Integrator integrator;

    vector<int> segments_list = { 4, 8, 16 }; 

    MethodResults simpson_results, gauss_results;
    simpson_results.name = "Simpson";
    gauss_results.name = "Gauss";

    cout << "ВЫЧИСЛЕНИЕ ИНТЕГРАЛОВ НА РАЗНЫХ СЕТКАХ" << endl;

    vector<MethodResults*> schemes = { &simpson_results, &gauss_results };
    vector<string> scheme_names = { "Simpson", "Gauss" };

    for (int scheme_idx = 0; scheme_idx < schemes.size(); scheme_idx++) {
        auto& results = *schemes[scheme_idx];
        string scheme_name = scheme_names[scheme_idx];

        cout << "\nСхема: " << scheme_name << endl;

        for (int i = 0; i < segments_list.size(); i++) {
            int n_segments = segments_list[i];
            double h = (b - a) / n_segments;
            results.h_values.push_back(h); // ДОБАВЛЕНО: сохраняем h

            double I_value;
            if (scheme_name == "Simpson") {
                I_value = integrator.simpson(phi, a, b, n_segments);
            }
            else {
                I_value = integrator.composite_gauss(phi, a, b, n_segments, 3);
            }

            results.I_h.push_back(I_value);
            double error = abs(I_star - I_value);
            results.errors.push_back(error);

            cout << "N = " << n_segments << endl;
            cout << "h = " << scientific << h << endl;
            cout << "I = " << scientific << I_value << endl;
            cout << "I* - I = " << scientific << error << endl;
            cout << endl;
        }
    }

    cout << "ОЦЕНКА ПОРЯДКА АППРОКСИМАЦИИ" << endl;

    for (int scheme_idx = 0; scheme_idx < schemes.size(); scheme_idx++) {
        auto& results = *schemes[scheme_idx];
        const vector<double>& errors = results.errors;
        const vector<double>& I_values = results.I_h;

        cout << "Схема " << results.name << ":" << endl;

        for (int i = 0; i < segments_list.size(); i++) {
            int n_segments = segments_list[i];
            double h = (b - a) / n_segments;

            double p_h;
            if (i == 0) {
                p_h = log(errors[0] / errors[1]) / log(2.0);
            }
            else if (i == 1) {
                p_h = log(errors[1] / errors[2]) / log(2.0);
            }
            else {
                p_h = log(errors[1] / errors[2]) / log(2.0);
            }

            cout << "h = " << scientific << h << ": p(h) = " << fixed << setprecision(6) << p_h << endl;
        }
        cout << endl;
    }

    cout << scientific << setprecision(6);
    const double k = 4.0;
    const double denominator = pow(2.0, k) - 1.0;  

    vector<int> extended_segments_list = { 4, 8, 16, 32 }; 
    vector<double> extended_h_values;
    vector<double> extended_simpson_I, extended_gauss_I;
    vector<double> extended_simpson_errors, extended_gauss_errors;

    for (int n_segments : extended_segments_list) {
        double h = (b - a) / n_segments;
        extended_h_values.push_back(h);

        double I_simpson = integrator.simpson(phi, a, b, n_segments);
        double I_gauss = integrator.composite_gauss(phi, a, b, n_segments, 3);

        extended_simpson_I.push_back(I_simpson);
        extended_gauss_I.push_back(I_gauss);
        extended_simpson_errors.push_back(abs(I_star - I_simpson));
        extended_gauss_errors.push_back(abs(I_star - I_gauss));
    }

    cout << "ТАБЛИЦА: МЕТОД СИМПСОНА" << endl;
    cout << setw(6) << "h" << setw(18) << "I*-I^h" << setw(28) << "(I*-I^h)/(I*-I^{h/2})"
        << setw(23) << "(I^{h/2}-I^h)/(2^k-1)" << setw(7) << "I^R" << setw(15) << "I*-I^R" << endl;

    for (size_t i = 0; i < simpson_results.h_values.size(); i++) { 
        double h = simpson_results.h_values[i];
        double error_current = simpson_results.errors[i];

        cout << setw(10) << h << setw(15) << error_current;

        if (i == 0) {
            double ratio = extended_simpson_errors[0] / extended_simpson_errors[1];
            double diff_ratio = (extended_simpson_I[1] - extended_simpson_I[0]) / denominator;
            double I_R = (pow(2.0, k) * extended_simpson_I[1] - extended_simpson_I[0]) / denominator;
            double error_R = abs(I_star - I_R);
            cout << setw(20) << ratio << setw(25) << diff_ratio << setw(15) << I_R << setw(15) << error_R;
        }
        else if (i == 1) {
            double ratio = extended_simpson_errors[1] / extended_simpson_errors[2];
            double diff_ratio = (extended_simpson_I[2] - extended_simpson_I[1]) / denominator;
            double I_R = (pow(2.0, k) * extended_simpson_I[2] - extended_simpson_I[1]) / denominator;
            double error_R = abs(I_star - I_R);
            cout << setw(20) << ratio << setw(25) << diff_ratio << setw(15) << I_R << setw(15) << error_R;
        }
        else {
            double ratio = extended_simpson_errors[2] / extended_simpson_errors[3];
            double diff_ratio = (extended_simpson_I[3] - extended_simpson_I[2]) / denominator;
            double I_R = (pow(2.0, k) * extended_simpson_I[3] - extended_simpson_I[2]) / denominator;
            double error_R = abs(I_star - I_R);
            cout << setw(20) << ratio << setw(25) << diff_ratio << setw(15) << I_R << setw(15) << error_R;
        }
        cout << endl;
    }

    cout << "\nТАБЛИЦА: МЕТОД ГАУССА" << endl;
    cout << setw(6) << "h" << setw(18) << "I*-I^h" << setw(28) << "(I*-I^h)/(I*-I^{h/2})"
        << setw(23) << "(I^{h/2}-I^h)/(2^k-1)" << setw(7) << "I^R" << setw(15) << "I*-I^R" << endl;

    for (size_t i = 0; i < gauss_results.h_values.size(); i++) { 
        double h = gauss_results.h_values[i];
        double error_current = gauss_results.errors[i];

        cout << setw(10) << h << setw(15) << error_current;

        if (i == 0) {
            double ratio = extended_gauss_errors[0] / extended_gauss_errors[1];
            double diff_ratio = (extended_gauss_I[1] - extended_gauss_I[0]) / denominator;
            double I_R = (pow(2.0, k) * extended_gauss_I[1] - extended_gauss_I[0]) / denominator;
            double error_R = abs(I_star - I_R);
            cout << setw(20) << ratio << setw(25) << diff_ratio << setw(15) << I_R << setw(15) << error_R;
        }
        else if (i == 1) {
            double ratio = extended_gauss_errors[1] / extended_gauss_errors[2];
            double diff_ratio = (extended_gauss_I[2] - extended_gauss_I[1]) / denominator;
            double I_R = (pow(2.0, k) * extended_gauss_I[2] - extended_gauss_I[1]) / denominator;
            double error_R = abs(I_star - I_R);
            cout << setw(20) << ratio << setw(25) << diff_ratio << setw(15) << I_R << setw(15) << error_R;
        }
        else {
            double ratio = extended_gauss_errors[2] / extended_gauss_errors[3];
            double diff_ratio = (extended_gauss_I[3] - extended_gauss_I[2]) / denominator;
            double I_R = (pow(2.0, k) * extended_gauss_I[3] - extended_gauss_I[2]) / denominator;
            double error_R = abs(I_star - I_R);
            cout << setw(20) << ratio << setw(25) << diff_ratio << setw(15) << I_R << setw(15) << error_R;
        }
        cout << endl;
    }
}

int main() {
    SetConsoleOutputCP(1251);

    double a = 0.05;
    double b = 0.31;
    double I_star = analytic_integral(a, b);

    cout << "Отрезок: [" << a << ", " << b << "]" << endl;
    cout << fixed << setprecision(8);
    cout << "Точное значение I* = " << I_star << endl;
    cout << endl;

    evaluate_integration_methods(a, b, I_star);

    return 0;
}