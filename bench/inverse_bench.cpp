#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include "bigint.hpp"
#include "fp.hpp"
#include "fpk.hpp"
#include "bench_framework.hpp"

using namespace field;

static constexpr BigInt<2>   p_2(2);
static constexpr BigInt<3>   p_5(5);
static constexpr BigInt<32>  p_30(1000000007ULL);
static constexpr BigInt<128> p_128 = (BigInt<128>(1) << 127) + ((BigInt<128>(1) << 127) - BigInt<128>(159));
static constexpr BigInt<256> p_255 = (BigInt<256>(1) << 255) - BigInt<256>(19);
static constexpr BigInt<512> p_512 = (BigInt<512>(1) << 511) + ((BigInt<512>(1) << 511) - BigInt<512>(569));

template<int K, int... Taps>
struct BinaryPoly {
    static constexpr std::array<Fp<p_2>, K + 1> value = []() {
        std::array<Fp<p_2>, K + 1> arr{};
        ((arr[Taps] = Fp<p_2>(1)), ...);
        return arr;
    }();
};

using Poly2_8   = BinaryPoly<8,   8, 4, 3, 1, 0>;
using Poly2_64  = BinaryPoly<64,  64, 4, 3, 1, 0>;
using Poly2_163 = BinaryPoly<163, 163, 7, 6, 3, 0>;
using Poly2_233 = BinaryPoly<233, 233, 74, 0>;

struct Poly5_3 {
    static constexpr std::array<Fp<p_5>, 4> value = {
        Fp<p_5>(1), Fp<p_5>(1), Fp<p_5>(0), Fp<p_5>(1) // t^3 + t + 1
    };
};

struct Poly30_4 {
    static constexpr std::array<Fp<p_30>, 5> value = {
        Fp<p_30>(2), Fp<p_30>(1), Fp<p_30>(0), Fp<p_30>(0), Fp<p_30>(1) // t^4 + t + 2
    };
};

struct Poly30_8 {
    static constexpr std::array<Fp<p_30>, 9> value = {
        Fp<p_30>(15), Fp<p_30>(1), Fp<p_30>(0), Fp<p_30>(0),
        Fp<p_30>(0),  Fp<p_30>(0), Fp<p_30>(0), Fp<p_30>(0), Fp<p_30>(1) // t^8 + t + 15
    };
};

struct Poly255_2 {
    static constexpr std::array<Fp<p_255>, 3> value = {
        Fp<p_255>(-2), Fp<p_255>(0), Fp<p_255>(1) // t^2 - 2
    };
};

template<auto Modulus>
Fp<Modulus> random_fp(std::mt19937_64& rng) {
    using Bint = std::decay_t<decltype(Modulus)>;
    constexpr std::size_t chunks = (Bint::bits + 63) / 64;
    Bint r(0ULL);
    for (std::size_t i = 0; i < chunks; ++i) {
        if constexpr (Bint::bits > 64) {
            r = (r << 64) + Bint(rng());
        } else {
            r = Bint(rng());
        }
    }
    return Fp<Modulus>(r);
}

template<typename Field>
Field random_nonzero_element(std::mt19937_64& rng) {
    Field elem{};
    do {
        if constexpr (requires { typename Field::BaseFp; }) {
            constexpr int deg = static_cast<int>(Field::modulus().size()) - 1;
            for (int i = 0; i < deg; ++i) {
                elem[static_cast<std::size_t>(i)] = random_fp<Field::characteristic>(rng);
            }
        } else {
            elem = random_fp<Field::characteristic>(rng);
        }
    } while (elem == Field(0));
    return elem;
}

inline void write_inv_csv(
        std::ofstream& csv_out,
        const std::string& group,
        const std::string& field_name,
        std::size_t param_val,
        const std::string& method,
        const FullStats& s) {
    csv_out << group << ","
            << "\"" << field_name << "\","
            << param_val << ","
            << method << ","
            << s.min << ","
            << s.median << ","
            << s.mean << ","
            << s.max << ","
            << s.stddev << ","
            << s.iqr << "\n";
}

template<typename Field>
void run_field_benchmark(
        std::ofstream& csv,
        const std::string& group,
        const std::string& name,
        std::size_t param_val,
        std::mt19937_64& rng,
        std::size_t samples = 1000) {
    std::vector<Field> inputs;
    inputs.reserve(samples);
    for (std::size_t i = 0; i < samples; ++i) {
        inputs.push_back(random_nonzero_element<Field>(rng));
    }

    std::size_t idx_flt = 0;
    FullStats stats_flt = benchmark_full_stats([&]() {
        auto res = inputs[idx_flt++ % samples].inv();
        do_not_optimize(res);
    }, samples);

    std::size_t idx_gcd = 0;
    FullStats stats_gcd = benchmark_full_stats([&]() {
        auto res = inputs[idx_gcd++ % samples].inv_gcd();
        do_not_optimize(res);
    }, samples);

    std::size_t idx_ct = 0;
    FullStats stats_ct = benchmark_full_stats([&]() {
        auto res = inputs[idx_ct++ % samples].inv_ct();
        do_not_optimize(res);
    }, samples);

    write_inv_csv(csv, group, name, param_val, "flt",    stats_flt);
    write_inv_csv(csv, group, name, param_val, "gcd",    stats_gcd);
    write_inv_csv(csv, group, name, param_val, "flt_ct", stats_ct);
}

void inv_benchmarks() {
    std::ofstream csv("plot/inv_results.csv");
    csv << "group,field,param_val,method,min_ns,median_ns,mean_ns,max_ns,stddev_ns,iqr_ns\n";

    std::mt19937_64 rng(42);

    // 1. Ciała proste F_p (k = 1) — skalowanie względem rozmiaru bitowego p
    run_field_benchmark<Fp<p_30>> (csv, "Fp", "F_p30",  30,  rng, 1000);
    run_field_benchmark<Fp<p_128>>(csv, "Fp", "F_p128", 128, rng, 1000);
    run_field_benchmark<Fp<p_255>>(csv, "Fp", "F_p255", 255, rng, 800);
    run_field_benchmark<Fp<p_512>>(csv, "Fp", "F_p512", 512, rng, 500);

    // 2. Ciała binarne F_{2^k} — skalowanie względem stopnia k
    run_field_benchmark<Fpk<p_2, 8,   Poly2_8>>  (csv, "F2m", "F_2^8",   8,   rng, 1000);
    run_field_benchmark<Fpk<p_2, 64,  Poly2_64>> (csv, "F2m", "F_2^64",  64,  rng, 1000);
    run_field_benchmark<Fpk<p_2, 163, Poly2_163>>(csv, "F2m", "F_2^163", 163, rng, 800);
    run_field_benchmark<Fpk<p_2, 233, Poly2_233>>(csv, "F2m", "F_2^233", 233, rng, 600);

    // 3. Ciała rozszerzone F_{p^k} (p > 2, k > 1)
    run_field_benchmark<Fpk<p_5,   3, Poly5_3>>  (csv, "Fpk", "F_5^3",   3, rng, 1000);
    run_field_benchmark<Fpk<p_30,  4, Poly30_4>> (csv, "Fpk", "F_p30^4", 4, rng, 800);
    run_field_benchmark<Fpk<p_30,  8, Poly30_8>> (csv, "Fpk", "F_p30^8", 8, rng, 600);
    run_field_benchmark<Fpk<p_255, 2, Poly255_2>>(csv, "Fpk", "F_p255^2",2, rng, 400);

    // 4. Test stałoczasowości: wejście trywialne vs losowe gęste (k=1 oraz k>1)
    {
        Fp<p_255> trivial_two(2ULL);
        write_inv_csv(csv, "CT_leak", "F_p255 [x=2]", 1, "flt",
            benchmark_full_stats([&]() { auto r = trivial_two.inv();     do_not_optimize(r); }, 800));
        write_inv_csv(csv, "CT_leak", "F_p255 [x=2]", 1, "gcd",
            benchmark_full_stats([&]() { auto r = trivial_two.inv_gcd(); do_not_optimize(r); }, 800));
        write_inv_csv(csv, "CT_leak", "F_p255 [x=2]", 1, "flt_ct",
            benchmark_full_stats([&]() { auto r = trivial_two.inv_ct();  do_not_optimize(r); }, 800));

        using FExt = Fpk<p_30, 8, Poly30_8>;
        FExt trivial_one(1);
        write_inv_csv(csv, "CT_leak", "F_p30^8 [x=1]", 2, "flt",
            benchmark_full_stats([&]() { auto r = trivial_one.inv();     do_not_optimize(r); }, 600));
        write_inv_csv(csv, "CT_leak", "F_p30^8 [x=1]", 2, "gcd",
            benchmark_full_stats([&]() { auto r = trivial_one.inv_gcd(); do_not_optimize(r); }, 600));
        write_inv_csv(csv, "CT_leak", "F_p30^8 [x=1]", 2, "flt_ct",
            benchmark_full_stats([&]() { auto r = trivial_one.inv_ct();  do_not_optimize(r); }, 600));
    }
}
