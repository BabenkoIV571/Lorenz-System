#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <complex>
#include <array>
#include <algorithm>
#include <string>
#include <stdexcept>

const double sigma = 10.0;
const double beta = 8.0 / 3.0;

struct Point {
    double x, y, z;
};

Point f(Point p, double rho) {
    return {sigma * (p.y - p.x),
            p.x * (rho - p.z) - p.y,
            p.x * p.y - beta * p.z};
}

Point add(Point p, Point k, double h) {
    return {p.x + h * k.x, p.y + h * k.y, p.z + h * k.z};
}

Point rk4(Point p, double rho, double h) {
    Point k1 = f(p, rho);
    Point k2 = f(add(p, k1, h / 2), rho);
    Point k3 = f(add(p, k2, h / 2), rho);
    Point k4 = f(add(p, k3, h), rho);

    return {
        p.x + h / 6 * (k1.x + 2*k2.x + 2*k3.x + k4.x),
        p.y + h / 6 * (k1.y + 2*k2.y + 2*k3.y + k4.y),
        p.z + h / 6 * (k1.z + 2*k2.z + 2*k3.z + k4.z)
    };
}

double distance(Point a, Point b) {
    return std::hypot(std::hypot(a.x - b.x, a.y - b.y), a.z - b.z);
}

using Complex = std::complex<double>;

std::array<Complex, 3> eigenvalues(double a, double b, double c) {
    double p = b - a*a/3;
    double q = 2*a*a*a/27 - a*b/3 + c;
    double D = q*q/4 + p*p*p/27;

    if (D >= 0) {
        double u = std::cbrt(-q/2 - std::copysign(std::sqrt(D), q));
        double v = 0;
        if (u != 0)
            v = -p/(3*u);

        double re = -(u + v)/2 - a/3;
        double im = std::sqrt(3.0)/2 * (u - v);
        return {Complex(u + v - a/3, 0), Complex(re, im), Complex(re, -im)};
    }

    double r = std::sqrt(-p/3);
    double theta = std::acos(std::clamp(-q/(2*r*r*r), -1.0, 1.0))/3;
    double pi = std::acos(-1.0);
    std::array<Complex, 3> roots;

    for (int i = 0; i < 3; ++i)
        roots[i] = Complex(2*r*std::cos(theta - 2*pi*i/3) - a/3, 0);

    return roots;
}

void equilibrium(Point p, double rho, double a, double b, double c,
                 std::ofstream& out) {
    auto roots = eigenvalues(a, b, c);
    double d = a*b - c;
    double eps = 1e-10 * (1 + std::abs(a*b) + std::abs(c));
    const char* status = "linear test inconclusive";

    if (a > 0 && b > 0 && c > 0 && d > eps)
        status = "asymptotically stable";
    else if (c < 0 || d < -eps)
        status = "unstable";

    std::cout << "(" << p.x << ", " << p.y << ", " << p.z << "): "
              << status << '\n';

    for (int i = 0; i < 3; ++i) {
        Complex root = roots[i];
        if (!std::isfinite(root.real()) || !std::isfinite(root.imag()))
            throw std::runtime_error("Eigenvalue calculation failed");
        out << rho << ',' << p.x << ',' << p.y << ',' << p.z << ','
            << i + 1 << ',' << root.real() << ',' << root.imag() << '\n';
        std::cout << "  lambda " << i + 1 << " = " << root << '\n';
    }
}

void equilibria(double rho, std::ofstream& out) {
    double a = sigma + beta + 1;
    double b = beta*(sigma + 1) + sigma*(1 - rho);
    double c = beta*sigma*(1 - rho);
    equilibrium({0, 0, 0}, rho, a, b, c, out);

    if (rho > 1) {
        double q = std::sqrt(beta*(rho - 1));
        b = beta*(sigma + rho);
        c = 2*sigma*beta*(rho - 1);
        equilibrium({q, q, rho - 1}, rho, a, b, c, out);
        equilibrium({-q, -q, rho - 1}, rho, a, b, c, out);
    }
}

void solve(double rho, double h, double T, const std::string& filename) {
    std::ofstream out(filename);
    if (!out)
        throw std::runtime_error("Cannot open " + filename);

    out << std::setprecision(17) << "t,x,y,z,x2,y2,z2,distance\n";
    Point p{1, 1, 1};
    Point q{1.000001, 1, 1};
    double t = 0;

    for (int n = 0; ; ++n) {
        double d = distance(p, q);
        if (!std::isfinite(d) || !std::isfinite(distance(p, {0, 0, 0})) ||
            !std::isfinite(distance(q, {0, 0, 0})))
            throw std::runtime_error("Integration failed; reduce the step");

        out << t << ',' << p.x << ',' << p.y << ',' << p.z << ','
            << q.x << ',' << q.y << ',' << q.z << ',' << d << '\n';

        if (t >= T)
            break;

        double next = std::min((n + 1)*h, T);
        double dt = next - t;
        if (dt <= 0)
            throw std::runtime_error("Step is too small");
        p = rk4(p, rho, dt);
        q = rk4(q, rho, dt);
        t = next;
    }

    out.close();
    if (!out)
        throw std::runtime_error("Write error");
}

double readNumber(const std::string& text) {
    std::size_t pos;
    double value = std::stod(text, &pos);
    if (pos != text.size() || !std::isfinite(value))
        throw std::runtime_error("Invalid number: " + text);
    return value;
}

int main(int argc, char* argv[]) {
    try {
        if (argc != 1 && argc != 5)
            throw std::runtime_error("Usage: lorenz [rho step time output.csv]");

        std::cout << std::setprecision(10);
        std::ofstream eig("eigenvalues.csv");
        if (!eig)
            throw std::runtime_error("Cannot open eigenvalues.csv");
        eig << std::setprecision(17) << "rho,x,y,z,index,real,imag\n";

        if (argc == 5) {
            double rho = readNumber(argv[1]);
            double h = readNumber(argv[2]);
            double T = readNumber(argv[3]);
            std::string filename = argv[4];
            if (h <= 0 || T < 0 || T/h > 10000000)
                throw std::runtime_error("Invalid parameters");
            if (filename == "eigenvalues.csv" || filename == "./eigenvalues.csv")
                throw std::runtime_error("Choose another output filename");
            equilibria(rho, eig);
            solve(rho, h, T, filename);
        } else {
            double values[] = {0.5, 10, 24, 28};
            const char* files[] = {"lorenz_05.csv", "lorenz_10.csv",
                                   "lorenz_24.csv", "lorenz_28.csv"};
            for (int i = 0; i < 4; ++i) {
                std::cout << "\nrho = " << values[i] << '\n';
                equilibria(values[i], eig);
                solve(values[i], 0.01, 50, files[i]);
            }
        }
        eig.close();
        if (!eig)
            throw std::runtime_error("Eigenvalues write error");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
