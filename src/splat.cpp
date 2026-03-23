

#include <vector>
#include <cmath>
#include <limits>
#include <iostream>
#include "splat.h"
// using namespace std; 

namespace splat {

int optimize_copy_number(double lamb, int h, int r, double t, int L, 
    int min_copy, int max_copy) 
{
    double opt_log_like = -std::numeric_limits<double>::infinity();
    int opt_c = 0;

    for (int c = min_copy; c <= max_copy; c++) {
        if (c == 1 && h > 0) {
            continue; // invalid: 1 copy can't explain overlaps
        } else if (c == 1 && h == 0) {
            return c; // valid: 1 copy, no overlaps
        } else {
            
            double term1 = r *  std::log(c);
            double term2 = h * (std::log(c) + std::log(c - 1));
            double term3 = -lamb * c * L;
            double term4 = -lamb * lamb * c * (c - 1) * L * t;
            double log_like = term1 + term2 + term3 + term4;
            // std::cout << "c: " << c << ", log_like: " << log_like << std::endl; 
            if (log_like > opt_log_like) {
                opt_log_like = log_like;
                opt_c = c;
            }
        }
    }

    return opt_c;
}

double estimate_lambda(const std::vector<int> &c_est, 
    const std::vector<int> &h,
    const std::vector<int> &r,
    int L, std::vector<double> t_vec) {

 
    double B = 0;
    double R = 0;
    double A = 0;
    double lamb;
    for (int i = 0; i < c_est.size(); i++) {
        if(c_est[i] > 1){
            B += t_vec[i]*c_est[i]*(c_est[i]-1);
            R += r[i] + 2*h[i];
            A += c_est[i];
        }
    
    }
    B = 2*L*B; 
    A = L*A;
    lamb = (2*R) / (A + std::sqrt(pow(A, 2) + 4*B*R));
    return lamb;
}

double compute_log_likelihood(double lamb, const std::vector<int> &c_est,
         const std::vector<int> &h,
         const std::vector<int> &r, 
         int L, const std::vector<double> &t_vec) {
    double log_likelihood = 0.0;

    for (int i = 0; i < c_est.size(); i++) {
        int c = c_est[i];
        if (c <= 1) continue;

        double log_lamb = std::log(lamb + 1e-12);
        double log_c = std::log(c + 1e-12);
        double log_c_pair = std::log(c * (c - 1) + 1e-12);
        double log_L = std::log(L);
        double log_t = std::log(t_vec[i] + 1e-12);

        double term1 = r[i] * (log_lamb + log_c + log_L);
        double term2 = lamb * c * L;
        double term3 = h[i] * (2 * log_lamb + log_c_pair + log_L + log_t);
        double term4 = pow(lamb, 2) * c * (c - 1) * L * t_vec[i];

        log_likelihood += term1 - term2 + term3 - term4;
    }

    return log_likelihood;
}

double splat(double lamb, std::vector<int> &c_est, const std::vector<int> &h, 
    const std::vector<int> &r, int L, 
    const std::vector<double> &t_vec, bool &converged, double tol, int max_iter) {

    int iter = 0;

    double prev_log_like =  -std::numeric_limits<double>::infinity();
    double cur_log_like = 0.0;

    while (!converged && iter < max_iter) {

        for(int i=0; i< c_est.size(); i++) {
            c_est[i]= optimize_copy_number(lamb, h[i], r[i], t_vec[i], L);
        }

        lamb  = estimate_lambda(c_est,h, r, L, t_vec);
        cur_log_like = compute_log_likelihood(lamb, c_est, h, r, L, t_vec);
        if (std::abs(cur_log_like - prev_log_like) < tol) {
            converged = true;
        }
        prev_log_like = cur_log_like;
        iter++;
    }

    return cur_log_like;

}


double splat(const std::vector<int> &c_init, std::vector<int> &c_est, 
    const std::vector<int> &h, const std::vector<int> &r, int L, 
    const std::vector<double>& t_vec, bool &converged, double tol, int max_iter)
{

    int iter = 0;

    double prev_log_like =  -std::numeric_limits<double>::infinity();
    double cur_log_like = 0.0;

    double lamb  = estimate_lambda(c_init,h, r, L, t_vec);

    while (!converged && iter < max_iter) {

        for(int i=0; i< c_est.size(); i++) {
            c_est[i]= optimize_copy_number(lamb, h[i], r[i], t_vec[i], L);
        }

        lamb  = estimate_lambda(c_est,h, r, L, t_vec);

        cur_log_like = compute_log_likelihood(lamb, c_est, h, r, L, t_vec);
        if (std::abs(cur_log_like - prev_log_like) < tol) {
            converged = true;
        }
        prev_log_like = cur_log_like;
        iter++;
    }

    return cur_log_like;

}


std::tuple<double,double, std::vector<int>> run_splat(double min_lamb, double max_lamb, 
    const std::vector<int> &h, const std::vector<int> &r, int L, 
    const std::vector<double>& t_vec, double tol, int max_iter) 
{
    std::vector<int> c_opt(h.size(), 0);    
    double lamb_opt = 0.0;
    double log_likelihood = -std::numeric_limits<double>::infinity();
    std::vector<int> c_est(h.size(), 0);
    for( double lamb = min_lamb; lamb <= max_lamb; lamb += 0.005) {
        std::fill(c_est.begin(), c_est.end(), 0); // <- Reset contents to zero
        bool converged = false;
        double cur_log_like = splat(lamb, c_est, h, r, L, t_vec, converged, tol, max_iter);
        if (converged && cur_log_like > log_likelihood) {
            log_likelihood = cur_log_like;
            c_opt = c_est;
            lamb_opt = lamb;
        }
    }
    
    return {
        lamb_opt,
        log_likelihood,
        c_opt
    };
}

std::tuple<double,double, std::vector<int>> run_splat(const std::vector<int> &c_init, 
    std::vector<int> &h, std::vector<int> &r, int L, 
    const std::vector<double> &t_vec, double tol, int max_iter) 
{
    std::vector<int> c_opt(h.size(), 0);    
    double lamb_opt = 0.0;
    double log_likelihood = -std::numeric_limits<double>::infinity();
    std::vector<int> c_est(h.size(), 0);

   
    std::fill(c_est.begin(), c_est.end(), 0); // <- Reset contents to zero
    bool converged = false;
    double cur_log_like = splat(c_init, c_est, h, r, L, t_vec, converged, tol, max_iter);
    double lamb  = estimate_lambda(c_est,h, r, L, t_vec);
    if (converged && cur_log_like > log_likelihood) {
        log_likelihood = cur_log_like;
        c_opt = c_est;
        lamb_opt = lamb;

    }
    
    return {
        lamb_opt,
        log_likelihood,
        c_opt
    };
}

} // namespace splat
