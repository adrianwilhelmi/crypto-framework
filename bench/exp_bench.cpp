#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "bigint.hpp"
#include "fp.hpp"
#include "fpk.hpp"
#include "elliptic.hpp"
#include "bench_framework.hpp"

using namespace field;
using namespace crypto;

template<uint64_t N>
BigInt<N> random_exp_with_hw(std::size_t bit_len, std::size_t hw, std::mt19937_64& rng) {
    BigInt<N> res(0ULL);
    if (bit_len == 0 || hw == 0) return res;
    if (bit_len > N) bit_len = N;
    if (hw > bit_len) hw = bit_len;

    res.set_bit(bit_len - 1, true);
    if (hw == 1) return res;

    std::array<std::size_t, N> positions{};
    const std::size_t avail = bit_len - 1;
    for (std::size_t i = 0; i < avail; ++i) {
        positions[i] = i;
    }

    const std::size_t needed = hw - 1;
    for (std::size_t i = 0; i < needed; ++i) {
        std::uniform_int_distribution<std::size_t> dist(i, avail - 1);
        std::swap(positions[i], positions[dist(rng)]);
        res.set_bit(positions[i], true);
    }
    return res;
}

template<uint64_t N>
std::vector<BigInt<N>> generate_exp_pool(
        std::size_t count, std::size_t bit_len, std::size_t hw, std::mt19937_64& rng) {
    std::vector<BigInt<N>> pool;
    pool.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        pool.push_back(random_exp_with_hw<N>(bit_len, hw, rng));
    }
    return pool;
}

template<auto Modulus>
std::vector<Fp<Modulus>> generate_random_fp_pool(std::size_t count, std::mt19937_64& rng) {
    using Bint = std::decay_t<decltype(Modulus)>;
    constexpr std::size_t chunks = (Bint::bits + 63) / 64;

    std::vector<Fp<Modulus>> pool;
    pool.reserve(count);
    while (pool.size() < count) {
        Bint r(0ULL);
        for (std::size_t c = 0; c < chunks; ++c) {
            if constexpr (Bint::bits > 64) {
                r = (r << 64) + Bint(rng());
            } else {
                r = Bint(rng());
            }
        }
        Fp<Modulus> elem(r);
        if (!elem.ct_is_zero()) {
            pool.push_back(elem);
        }
    }
    return pool;
}

template<typename BinField, int K>
std::vector<BinField> generate_random_f2m_pool(std::size_t count, std::mt19937_64& rng) {
    std::vector<BinField> pool;
    pool.reserve(count);
    while (pool.size() < count) {
        BinField elem;
        for (int b = 0; b < K; ++b) {
            if (rng() & 1ULL) {
                elem[static_cast<std::size_t>(b)] = 1;
            }
        }
        if (!elem.ct_is_zero()) {
            pool.push_back(elem);
        }
    }
    return pool;
}

template<typename Curve, typename PointType>
std::vector<PointType> generate_random_curve_points(
        const Curve& curve, const PointType& generator, std::size_t count, std::mt19937_64& rng) {
    std::vector<PointType> pts;
    pts.reserve(count);
    while (pts.size() < count) {
        std::uint64_t k = rng();
        if (k == 0) continue;
        PointType pt = curve.mul(generator, k);
        if (!pt.is_infinity()) {
            pts.push_back(pt);
        }
    }
    return pts;
}

template<typename Field, uint64_t N>
Field naive_pow(Field base, BigInt<N> exp) {
    Field result = []() {
        if constexpr (requires { typename Field::BaseFp; }) {
            return Field(typename Field::BaseFp(1));
        } else {
            return Field(1ULL);
        }
    }();

    while (!exp.is_zero()) {
        if (exp.is_odd()) result *= base;
        exp >>= 1;
        if (!exp.is_zero()) base *= base;
    }
    return result;
}

inline void write_csv_row(
        std::ofstream& csv_out,
        const std::string& group,
        const std::string& param_label,
        std::size_t bit_len,
        std::size_t hw,
        const std::string& method,
        const FullStats& s) {
    csv_out << group << ","
            << "\"" << param_label << "\","
            << bit_len << ","
            << hw << ","
            << method << ","
            << s.min << ","
            << s.median << ","
            << s.mean << ","
            << s.max << ","
            << s.stddev << ","
            << s.iqr << "\n";
}

static constexpr BigInt<2>   p_2(2);
static constexpr BigInt<256> p_255 = (BigInt<256>(1) << 255) - BigInt<256>(19);

struct Poly163 {
    static constexpr std::array<Fp<p_2>, 164> value = []() {
        std::array<Fp<p_2>, 164> arr{};
        arr[163] = Fp<p_2>(1); arr[7] = Fp<p_2>(1);
        arr[6] = Fp<p_2>(1);   arr[3] = Fp<p_2>(1); arr[0] = Fp<p_2>(1);
        return arr;
    }();
};

void exp_benchmarks(){
    std::ofstream csv("plot/exp_results.csv");
    csv << "group,label,bit_len,hw,method,min_ns,median_ns,mean_ns,max_ns,stddev_ns,iqr_ns\n";

    std::mt19937_64 rng(1);

	std::cout << "1\n";
    {
        constexpr std::size_t samples = 400;
        const auto bases = generate_random_fp_pool<p_255>(samples, rng);

        for (std::size_t bits : {1, 16, 64, 128, 256}) {
            const auto exps = generate_exp_pool<256>(samples, bits, 1, rng);
            const std::string lbl = std::to_string(bits) + "-bit (HW=1)";

            std::size_t idx_n = 0, idx_ct = 0;
            auto s_naive = benchmark_full_stats([&]() {
                std::size_t i = idx_n++ % samples;
                auto r = naive_pow(bases[i], exps[i]);
                do_not_optimize(r);
            }, samples);
            auto s_ct = benchmark_full_stats([&]() {
                std::size_t i = idx_ct++ % samples;
                auto r = bases[i].pow_ct(exps[i]);
                do_not_optimize(r);
            }, samples);

            write_csv_row(csv, "Fp_bitlen", lbl, bits, 1, "pow_naive", s_naive);
            write_csv_row(csv, "Fp_bitlen", lbl, bits, 1, "pow_ct",    s_ct);
        }

        for (std::size_t hw : {1, 16, 64, 128, 256}) {
            const auto exps = generate_exp_pool<256>(samples, 256, hw, rng);
            const std::string lbl = "256-bit (HW=" + std::to_string(hw) + ")";

            std::size_t idx_n = 0, idx_ct = 0;
            auto s_naive = benchmark_full_stats([&]() {
                std::size_t i = idx_n++ % samples;
                auto r = naive_pow(bases[i], exps[i]);
                do_not_optimize(r);
            }, samples);
            auto s_ct = benchmark_full_stats([&]() {
                std::size_t i = idx_ct++ % samples;
                auto r = bases[i].pow_ct(exps[i]);
                do_not_optimize(r);
            }, samples);

            write_csv_row(csv, "Fp_hw", lbl, 256, hw, "pow_naive", s_naive);
            write_csv_row(csv, "Fp_hw", lbl, 256, hw, "pow_ct",    s_ct);
        }
    }

	std::cout << "2\n";
    {
        using BinField = Fpk<p_2, 163, Poly163>;
        constexpr std::size_t samples = 300;
        const auto bases = generate_random_f2m_pool<BinField, 163>(samples, rng);

        for (auto [bits, hw] : std::vector<std::pair<std::size_t, std::size_t>>{
                {16, 1}, {163, 1}, {163, 82}, {163, 163}}) {
            const auto exps = generate_exp_pool<163>(samples, bits, hw, rng);
            const std::string lbl = std::to_string(bits) + "b, HW=" + std::to_string(hw);

            std::size_t idx_n = 0, idx_ct = 0;
            auto s_naive = benchmark_full_stats([&]() {
                std::size_t i = idx_n++ % samples;
                auto r = naive_pow(bases[i], exps[i]);
                do_not_optimize(r);
            }, samples);
            auto s_ct = benchmark_full_stats([&]() {
                std::size_t i = idx_ct++ % samples;
                auto r = bases[i].pow_ct(exps[i]);
                do_not_optimize(r);
            }, samples);

            write_csv_row(csv, "F2_163", lbl, bits, hw, "pow_naive", s_naive);
            write_csv_row(csv, "F2_163", lbl, bits, hw, "pow_ct",    s_ct);
        }
    }

	std::cout << "3\n";
    {
        using Field = Fp<p_255>;
        EllipticCurve<Field> curve(Field(1), Field(2));
        const auto G = curve.point(
            Field(2ULL),
            Field(BigInt<256>::from_string(
                "30059678940866782044530351273879546575252592202073690998176158551972669485670"
            ))
        );

        constexpr std::size_t samples = 150;
        const auto points = generate_random_curve_points(curve, G, samples, rng);

        const std::vector<std::tuple<std::string, std::size_t, std::size_t, std::uint64_t>> scalars = {
            {"1-bit  (HW=1)",  1,  1,  1ULL},
            {"16-bit (HW=1)",  16, 1,  1ULL << 15},
            {"64-bit (HW=1)",  64, 1,  1ULL << 63},
            {"64-bit (HW=32)", 64, 32, 0xAAAAAAAAAAAAAAAAULL},
            {"64-bit (HW=64)", 64, 64, ~0ULL}
        };

        for (const auto& [lbl, bits, hw, k] : scalars) {
            std::size_t idx_n = 0, idx_ct = 0;
            auto s_naive = benchmark_full_stats([&]() {
                auto Q = curve.mul(points[idx_n++ % samples], k);
                do_not_optimize(Q);
            }, samples);
            auto s_ct = benchmark_full_stats([&]() {
                auto Q = curve.mul_ct(points[idx_ct++ % samples], k);
                do_not_optimize(Q);
            }, samples);

            write_csv_row(csv, "EC_Fp255", lbl, bits, hw, "mul_naive", s_naive);
            write_csv_row(csv, "EC_Fp255", lbl, bits, hw, "mul_ct",    s_ct);
        }
    }

	std::cout << "4\n";
    {
        using BinField = Fpk<p_2, 163, Poly163>;
        BinField a_bin(Fp<p_2>(1));
        BinField b_bin;
        b_bin[1] = 1; b_bin[2] = 1;
        EllipticCurve<BinField> curve(a_bin, b_bin);

        BinField gx(Fp<p_2>(1));
        BinField gy;
        gy[1] = 1;
        const auto G = curve.point(gx, gy);

        constexpr std::size_t samples = 150;
        const auto points = generate_random_curve_points(curve, G, samples, rng);

        const std::vector<std::tuple<std::string, std::size_t, std::size_t, std::uint64_t>> scalars = {
            {"1-bit  (HW=1)",  1,  1,  1ULL},
            {"16-bit (HW=1)",  16,  1,  1ULL << 15},
            {"32-bit (HW=1)",  32,  1,  1ULL << 31},
            {"64-bit (HW=1)",  64, 1,  1ULL << 63},
            {"64-bit (HW=32)", 64, 32, 0xAAAAAAAAAAAAAAAAULL},
            {"64-bit (HW=64)", 64, 64, ~0ULL}
        };

        for (const auto& [lbl, bits, hw, k] : scalars) {
            std::size_t idx_n = 0, idx_ct = 0;
            auto s_naive = benchmark_full_stats([&]() {
                auto Q = curve.mul(points[idx_n++ % samples], k);
                do_not_optimize(Q);
            }, samples);
            auto s_ct = benchmark_full_stats([&]() {
                auto Q = curve.mul_ct(points[idx_ct++ % samples], k);
                do_not_optimize(Q);
            }, samples);

            write_csv_row(csv, "EC_F2_163", lbl, bits, hw, "mul_naive", s_naive);
            write_csv_row(csv, "EC_F2_163", lbl, bits, hw, "mul_ct",    s_ct);
        }
    }
}
