#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <gmpxx.h>

#include "generate.hpp"
#include "runners.hpp"

int main()
{
    gmp_randclass rng(gmp_randinit_mt);
    rng.seed(42);

    std::ofstream summary("summary.csv");
    summary << "k,trial,q,p_theor,p_exp\n";

    const double PTarget = 0.95;
    const int    M       = 1000;
    const int    bits    = 64;
    const int    TRIALS  = 5;
    const int    K_MAX   = 8;

    for (int k = 1; k <= K_MAX; ++k) {
        std::cout << "k = " << k << ":\n";

        for (int t = 0; t < TRIALS; ++t) {
            std::vector<mpz_class> qd;
            mpz_class q = generate::q_from_small_primes(k, rng, qd);

            mpz_class R;
            mpz_class m = generate::m_for_q(q, bits, rng, R);

            double p_theor = 1.0;
            for (auto& d : qd)
                p_theor *= (1.0 - 1.0 / d.get_d());


            std::vector<int> rounds;
            double p_exp = runners::run_find_element_with_order(
                q, qd, m, rng, PTarget, M, rounds);


            summary << k << "," << t << "," << q << ","
                    << p_theor << "," << p_exp << "\n";


            std::cout << "  trial " << t
                      << ": q = " << q
                      << ", p = " << p_theor << "\n";
        }
    }

    return 0;
}