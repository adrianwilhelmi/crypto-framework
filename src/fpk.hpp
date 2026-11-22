#pragma once

#include<array>
#include<cstddef>
#include<cstdint>
#include<stdexcept>
#include<vector>

#include"bigint.hpp"
#include"utils.hpp"
#include"polynomial_utils.hpp"
#include"fp.hpp"

namespace field{

template<auto p, int k>
struct AutoIrreducible{
	static constexpr std::array<Fp<p>, k+1> value =
		utils::find_first_irreducible<p, static_cast<std::size_t>(k)>();
};


template<auto p, int k, typename IrreduciblePolynomial>
//requires(utils::is_prime<decltype(p)::bits>(p))
class FpkImpl;

template<auto p, int k, typename IrreduciblePolynomial>
requires(p==2 && k>1)
class FpkBinaryImpl;


template<auto p, int k, typename IP>
struct FpkSelector{
	using type = FpkImpl<p,k,IP>;
};

template<auto p, typename IP>
struct FpkSelector<p,1,IP>{
	using type = Fp<p>;
};

template<auto p, int k, typename IP>
requires(p==2 && k > 1)
struct FpkSelector<p,k,IP>{
	using type = FpkBinaryImpl<p,k,IP>;
};

template<auto p, int k, typename IP = AutoIrreducible<p,k>>
requires(k >= 1)
using Fpk = typename FpkSelector<p,k,IP>::type;



template<auto p, int k, typename IrreduciblePolynomial = AutoIrreducible<p,k>>
//requires(utils::is_prime<decltype(p)::bits>(p))
class FpkImpl{
public:
	using bint_t = std::decay_t<decltype(p)>;
	using BaseFp = Fp<p>;

	static constexpr bint_t characteristic = p;
	static constexpr int extension_degree = k;

	constexpr FpkImpl() noexcept {
		element_.fill(BaseFp(0));
	}

	constexpr FpkImpl(const std::array<BaseFp, k>& coeffs) noexcept
		: element_(coeffs) {}

	constexpr FpkImpl(BaseFp val) noexcept{
		element_.fill(BaseFp(0));
		element_[0] = val;
	}

	constexpr FpkImpl(uint64_t val) noexcept : FpkImpl(BaseFp(val)) {}
	constexpr FpkImpl(int val) noexcept : FpkImpl(BaseFp(val)) {}

	constexpr BaseFp& operator[](std::size_t i) noexcept {
		return element_[i];
	}

	constexpr const BaseFp& operator[](std::size_t i) const noexcept {
		return element_[i];
	}

	constexpr FpkImpl operator-() const noexcept{
		FpkImpl res;
		for(std::size_t i = 0; i < k; ++i){
			res[i] = -element_[i];
		}
		return res;
	}

	constexpr FpkImpl& operator+=(const FpkImpl& rhs) noexcept{
		for(std::size_t i = 0; i < k; ++i){
			element_[i] += rhs[i];
		}
		return *this;
	}

	constexpr FpkImpl& operator-=(const FpkImpl& rhs) noexcept{
		for(std::size_t i = 0; i < k; ++i){
			element_[i] -= rhs[i];
		}
		return *this;
	}

	constexpr FpkImpl& operator*=(const FpkImpl& rhs) noexcept{
		// assuming that irreducible polynomial is monic
		std::array<BaseFp, 2*k-1> product{};

		for(std::size_t i = 0; i < k; ++i){
			for(std::size_t j = 0; j < k; ++j){
				product[i+j] += element_[i] * rhs[j];
			}
		}

		for(int d = 2 * k - 2; d >= k; --d){
			const BaseFp factor = product[d];
			//if(factor == BaseFp(0)) continue;

			for(int i = 0; i <= k; ++i){
				product[d-k+i] -= factor * irred_[i];
			}
		}

		for(std::size_t i = 0; i < k; ++i){
			element_[i] = product[i];
		}

		return *this;
	}

	template<typename ExpType = bint_t>
	constexpr FpkImpl pow(ExpType exponent) const{
		FpkImpl base = *this;
		FpkImpl result(BaseFp(1));

		if constexpr(std::is_integral_v<ExpType>){
			while(exponent > 0){
				if(exponent & 1ULL) result *= base;
				exponent >>= 1ULL;
				if(exponent > 0) base *= base;
			}
		}
		else{
			while(!exponent.is_zero()){
				if(exponent.is_odd()) result *= base;
				exponent >>= 1ULL;
				if(!exponent.is_zero()) base *= base;
			}
		}

		return result;
	}

	constexpr FpkImpl inv() const{
		if(is_zero()){
			throw std::domain_error("div by 0 in FpkImpl");
		}

		// a^(-1) = a^(p^k - 2)
		FpkImpl result = pow(p-2);
		FpkImpl power = pow(p);

		for(int i = 1; i < k; ++i){
			result *= power.pow(p-1);

			if(i+1 < k){
				power = power.pow(p);
			}
		}

		return result;
	}

	constexpr FpkImpl inv_gcd() const{
		if(is_zero()){
			throw std::domain_error("div by 0 in fpk");
		}

		std::array<BaseFp, k+1> r0 = irred_;
		std::array<BaseFp, k+1> r1{};
		for(std::size_t i = 0; i < k; ++i) r1[i] = element_[i];

		std::array<BaseFp, k+1> t0{};
		std::array<BaseFp, k+1> t1{};
		t1[0] = BaseFp(1);

		auto deg = [](const std::array<BaseFp,k+1>& poly) constexpr -> int{
			for(int i = k; i >= 0; --i){
				if(poly[i] != BaseFp(0)) return i;
			}
			return -1;
		};

		int d0 = deg(r0);
		int d1 = deg(r1);

		while(d1 >= 0){
			int dt1 = deg(t1);

			while(d0 >= d1){
				int shift = d0 - d1;
				BaseFp factor = r0[d0] / r1[d1];

				for(int i = 0; i <= d1; ++i){
					r0[i+shift] -= factor*r1[i];
				}
				for(int i = 0; i <= dt1; ++i){
					t0[i+shift] -= factor*t1[i];
				}

				d0 = deg(r0);
			}

			auto tmp_r = r0;
			r0 = r1;
			r1 = tmp_r;

			auto tmp_t = t0;
			t0 = t1;
			t1 = tmp_t;

			d0 = d1;
			d1 = deg(r1);
		}

		BaseFp inv_lead = r0[0].inv();
		FpkImpl result;
		for(std::size_t i = 0; i < k; ++i){
			result[i] = t0[i] * inv_lead;
		}

		return result;
	}

	constexpr FpkImpl& operator/=(const FpkImpl& rhs){
		return *this *= rhs.inv();
	}

	friend constexpr FpkImpl operator+(FpkImpl lhs, const FpkImpl& rhs){
		lhs += rhs;
		return lhs;
	}

	friend constexpr FpkImpl operator-(FpkImpl lhs, const FpkImpl& rhs){
		lhs -= rhs;
		return lhs;
	}

	friend constexpr FpkImpl operator*(FpkImpl lhs, const FpkImpl& rhs){
		lhs *= rhs;
		return lhs;
	}

	friend constexpr FpkImpl operator/(FpkImpl lhs, const FpkImpl& rhs){
		lhs /= rhs;
		return lhs;
	}

	constexpr bool operator==(const FpkImpl& rhs) const noexcept{
		for(std::size_t i = 0; i < k; ++i){
			if(element_[i] != rhs[i]) return false;
		}
		return true;
	}

	constexpr bool operator!=(const FpkImpl& rhs) const noexcept{return !(*this==rhs);}


	constexpr bool is_zero() const noexcept{
		for(const auto& coeff : element_){
			if(coeff != BaseFp(0)){
				return false;
			}
		}
		return true;
	}

	static constexpr const std::array<BaseFp,k+1>& modulus() noexcept{
		return irred_;
	}

	static constexpr void cswap(FpkImpl& a, FpkImpl& b, bool swap) noexcept{
		for(std::size_t i = 0; i < static_cast<std::size_t>(k); ++i){
			BaseFp::cswap(a.element_[i], b.element_[i], swap);
		}
	}

	static constexpr FpkImpl select(
			const FpkImpl& when_true, 
			const FpkImpl& when_false, 
			bool cond) noexcept{
		FpkImpl res;
		for(std::size_t i = 0; i < static_cast<std::size_t>(k); ++i){
			res.element_[i] = BaseFp::select(
				when_true.element_[i],
				when_false.element_[i],
				cond
			);
		}
		return res;
	}

	constexpr bool ct_is_zero() const noexcept{
		bool all_zero = true;
		for(std::size_t i = 0; i < static_cast<std::size_t>(k); ++i){
			all_zero &= element_[i].ct_is_zero();
		}
		return all_zero;
	}

	constexpr bool ct_eq(const FpkImpl& rhs) const noexcept{
		bool eq = true;
		for(std::size_t i = 0; i < static_cast<std::size_t>(k); ++i)
			eq &= element_[i].ct_eq(rhs.element_[i]);
		return eq;
	}

	template<typename ExpType = bint_t>
	constexpr FpkImpl pow_ct(const ExpType& exponent) const{
		FpkImpl r0(BaseFp(1));
		FpkImpl r1 = *this;

		if constexpr(std::is_integral_v<ExpType>){
			using UExp = std::make_unsigned_t<ExpType>;
			const UExp exp = static_cast<UExp>(exponent);
			constexpr std::size_t total_bits = sizeof(UExp) * 8;

			for(std::size_t i = total_bits; i-- > 0;){
				const bool bit = ((exp >> i) & UExp(1)) != 0;
				cswap(r0, r1, bit);
				r1 *= r0;
				r0 *= r0;
				cswap(r0, r1, bit);
			}
		}
		else{
			constexpr std::size_t total_bits = 
				static_cast<std::size_t>(ExpType::bits);

			for(std::size_t i = total_bits; i-- > 0;){
				const bool bit = exponent.get_bit(i);
				cswap(r0, r1, bit);
				r1 *= r0;
				r0 *= r0;
				cswap(r0, r1, bit);
			}
		}
		return r0;
	}

	constexpr FpkImpl inv_ct() const{
		if(ct_is_zero())
			throw std::domain_error("div by 0 in FpkImpl");

		FpkImpl result = pow_ct(p-2);
		FpkImpl power = pow_ct(p);

		for(int i = 1; i < k; ++i){
			result *= power.pow_ct(p-1);
			if(i+1<k) power = power.pow_ct(p);
		}

		return result;
	}

private:
	std::array<BaseFp, k> element_;
	inline static constexpr std::array<BaseFp,k+1> irred_ = IrreduciblePolynomial::value;
};



// partial specialization for k = 2
template<auto p, int k, typename IrreduciblePolynomial = AutoIrreducible<p,k>>
requires(p==2 && k>1)
class FpkBinaryImpl{
public:
	using bint_t = std::decay_t<decltype(p)>;
	static constexpr bint_t characteristic = p;
	static constexpr int extension_degree = k;

	using BaseFp = Fp<p>;

	static constexpr std::size_t word_count = static_cast<std::size_t>((k+63)/64);

	struct BitRef{
		std::uint64_t& word;
		std::size_t bit_idx;

		constexpr BitRef& operator=(const BitRef&rhs) noexcept{
			return *this = static_cast<BaseFp>(rhs);
		}

		constexpr BitRef& operator=(BaseFp val) noexcept{
			if(val.value() == 1) word |= (1ULL << bit_idx);
			else word &= ~(1ULL << bit_idx);
			return *this;
		}

		constexpr BitRef& operator=(int val) noexcept{
			return *this = BaseFp(val);
		}

		constexpr operator BaseFp() const noexcept{
			return BaseFp(static_cast<int>((word >> bit_idx) & 1ULL));
		}

		constexpr bool operator==(int val) const noexcept{
			return static_cast<BaseFp>(*this) == BaseFp(val);
		}

		constexpr bool operator!=(int val) const noexcept{
			return !(*this == val);
		}
	};

	constexpr FpkBinaryImpl() noexcept{
		words_.fill(0);
	}

	constexpr FpkBinaryImpl(const std::array<BaseFp,k>& coeffs) noexcept{
		for(std::size_t i = 0; i < k; ++i){
			if(coeffs[i].value() == 1){
				words_[i/64] |= (1ULL << (i%64));
			}
		}
	}

	constexpr FpkBinaryImpl(BaseFp val) noexcept{
		words_.fill(0);
		if(val.value() == 1) words_[0] = 1ULL;
	}

	constexpr BitRef operator[](std::size_t i) noexcept {
		return BitRef{words_[i/64], i%64};
	}
	constexpr BaseFp operator[](std::size_t i) const noexcept {
		return BaseFp(
			static_cast<int>((words_[i/64] >> (i%64)) & 1ULL)
		);
	}

	// -a = a
	constexpr FpkBinaryImpl operator-() const noexcept {return *this;}

	constexpr FpkBinaryImpl& operator+=(const FpkBinaryImpl& rhs) noexcept{
		for(std::size_t i = 0; i < word_count; ++i){
			words_[i] ^= rhs.words_[i];
		}
		return *this;
	}

	constexpr FpkBinaryImpl& operator-=(const FpkBinaryImpl& rhs) noexcept{
		return *this += rhs;
	}

	/*
	// shift and xor
	constexpr FpkBinaryImpl& operator*=(const FpkBinaryImpl& rhs) noexcept{
		FpkBinaryImpl res;
		FpkBinaryImpl a = *this;

		// A,B - polynomials
		// A(x) B(x) = sum A(x)*b_i*x^i

		for(std::size_t i = 0; i < static_cast<std::size_t>(k); ++i){
			if(rhs[i] == 1) res += a;
			a.shift_left_and_reduce();
		}

		*this=res;
		return *this;
	}
	*/

	constexpr FpkBinaryImpl inv() const{
		if(is_zero()) throw std::domain_error("div by 0 in FpkBinaryImpl<2,k>");

		FpkBinaryImpl result(BaseFp(1));
		FpkBinaryImpl power = *this;

		for(int i = 1; i < k; ++i){
			power *= power;
			result *= power;
		}

		return result;
	}

	constexpr FpkBinaryImpl inv_gcd() const{
		if(is_zero()) throw std::domain_error("div by 0 in FpkBinaryImpl<2,k>");

		constexpr std::size_t ext_words = static_cast<std::size_t>((k+64)/64);

		std::array<std::uint64_t, ext_words> r0{};
		for(std::size_t i = 0; i < word_count; ++i){
			r0[i] = irred_words_[i];
		}

		r0[static_cast<std::size_t>(k)/64] |= (1ULL << (static_cast<std::size_t>(k)%64));

		std::array<std::size_t, ext_words> r1{};
		for(std::size_t i = 0; i < word_count; ++i) r1[i] = words_[i];

		std::array<uint64_t, ext_words> t0{};
		std::array<uint64_t, ext_words> t1{};
		t1[0] = 1ULL;

		auto deg = [](const std::array<uint64_t, ext_words>& poly) constexpr noexcept -> int{
			for(std::size_t w = ext_words; w-- > 0; ){
				if(poly[w] != 0){
					for(int b = 63; b >= 0; --b){
						if((poly[w] >> b) & 1ULL){
							return static_cast<int>(w*64)+b;
						}
					}
				}
			}
			return -1;
		};

		auto xor_shifted = [](std::array<std::uint64_t, ext_words>& dst,
                              const std::array<std::uint64_t, ext_words>& src,
                              int shift) constexpr noexcept {
            const std::size_t w_shift = static_cast<std::size_t>(shift) / 64;
            const std::size_t b_shift = static_cast<std::size_t>(shift) % 64;

            if (b_shift == 0) {
                for (std::size_t i = 0; i + w_shift < ext_words; ++i) {
                    dst[i + w_shift] ^= src[i];
                }
            } else {
                const std::size_t inv_b = 64 - b_shift;
                for (std::size_t i = 0; i + w_shift < ext_words; ++i) {
                    dst[i + w_shift] ^= (src[i] << b_shift);
                    if (i + w_shift + 1 < ext_words) {
                        dst[i + w_shift + 1] ^= (src[i] >> inv_b);
                    }
                }
            }
        };

		int d0 = k;
		int d1 = deg(r1);

		while(d1 > 0){
			while(d0 >= d1){
				int shift = d0 - d1;
				xor_shifted(r0, r1, shift);
				xor_shifted(t0, t1, shift);
				d0 = deg(r0);
			}

			auto tmp_r = r0;
			r0 = r1;
			r1 = tmp_r;

			auto tmp_t = t0;
			t0 = t1;
			t1 = tmp_t;

			d0 = d1;
			d1 = deg(r1);
		}

		if(d1 < 0){
			throw std::domain_error("element not invertible in f2m");
		}

		FpkBinaryImpl result;
		for(std::size_t i = 0; i < word_count; ++i){
			result.words_[i] = t1[i];
		}
		return result;
	}

	constexpr FpkBinaryImpl pow(std::uint64_t exponent) const{
		FpkBinaryImpl base = *this;
		FpkBinaryImpl result(BaseFp(1));

		while(exponent > 0){
			if(exponent & 1ULL) result *= base;
			exponent >>= 1ULL;
			if(exponent > 0) base *= base;
		}

		return result;
	}

	constexpr FpkBinaryImpl& operator/=(const FpkBinaryImpl& rhs) {
		return *this *= rhs.inv();
	}

	friend constexpr FpkBinaryImpl operator+(
			FpkBinaryImpl lhs,
			const FpkBinaryImpl& rhs){
		return lhs+=rhs;
	}

	friend constexpr FpkBinaryImpl operator-(
			FpkBinaryImpl lhs,
			const FpkBinaryImpl& rhs){
		return lhs+=rhs;
	}

	friend constexpr FpkBinaryImpl operator*(
			FpkBinaryImpl lhs,
			const FpkBinaryImpl& rhs){
		return lhs*=rhs;
	}

	friend constexpr FpkBinaryImpl operator/(
			FpkBinaryImpl lhs,
			const FpkBinaryImpl& rhs){
		return lhs/=rhs;
	}

	constexpr bool operator==(const FpkBinaryImpl& rhs) const noexcept{
		return words_ == rhs.words_;
	}
	constexpr bool operator!=(const FpkBinaryImpl& rhs) const noexcept{
		return words_ != rhs.words_;
	}

	constexpr bool is_zero() const noexcept{
		for(std::size_t i = 0; i < word_count; ++i){
			if(words_[i] != 0) return false;
		}
		return true;
	}

	static constexpr const std::array<BaseFp,k+1>& modulus() noexcept{
		return IrreduciblePolynomial::value;
	}

	static constexpr void cswap(FpkBinaryImpl& a, FpkBinaryImpl& b, bool swap) noexcept {
		const std::uint64_t mask = BigInt<k>::ct_mask(swap);
		for (std::size_t i = 0; i < word_count; ++i) {
			const std::uint64_t diff = mask & (a.words_[i] ^ b.words_[i]);
			a.words_[i] ^= diff;
			b.words_[i] ^= diff;
		}
	}

	static constexpr FpkBinaryImpl select(
			const FpkBinaryImpl& when_true, const FpkBinaryImpl& when_false, bool cond) noexcept {
		const std::uint64_t mask = BigInt<k>::ct_mask(cond);
		FpkBinaryImpl res;
		for (std::size_t i = 0; i < word_count; ++i) {
			res.words_[i] = 
				when_false.words_[i] ^ (mask & (when_true.words_[i] ^ when_false.words_[i]));
		}
		return res;
	}

	constexpr bool ct_is_zero() const noexcept{
		std::uint64_t acc = 0;
		for (std::size_t i = 0; i < word_count; ++i)
			acc |= words_[i];
		return acc == 0;
	}

	constexpr bool ct_eq(const FpkBinaryImpl& rhs) const noexcept{
		std::uint64_t diff = 0;
		for (std::size_t i = 0; i < word_count; ++i)
			diff |= (words_[i] ^ rhs.words_[i]);
		return diff == 0;
	}

	constexpr FpkBinaryImpl& operator*=(const FpkBinaryImpl& rhs) noexcept {
		FpkBinaryImpl res;
		FpkBinaryImpl a = *this;

		for (std::size_t i = 0; i < static_cast<std::size_t>(k); ++i) {
			const bool bit = ((rhs.words_[i / 64] >> (i % 64)) & 1ULL) != 0;
			const std::uint64_t mask = BigInt<k>::ct_mask(bit);
			for (std::size_t w = 0; w < word_count; ++w) {
				res.words_[w] ^= (a.words_[w] & mask);
			}
			a.shift_left_and_reduce();
		}

		*this = res;
		return *this;
	}

	template<typename ExpType = std::uint64_t>
	constexpr FpkBinaryImpl pow_ct(const ExpType& exponent) const {
		FpkBinaryImpl r0(BaseFp(1));
		FpkBinaryImpl r1 = *this;

		if constexpr (std::is_integral_v<ExpType>) {
			using UExp = std::make_unsigned_t<ExpType>;
			const UExp exp = static_cast<UExp>(exponent);
			constexpr std::size_t total_bits = sizeof(UExp) * 8;

			for (std::size_t i = total_bits; i-- > 0; ) {
				const bool bit = ((exp >> i) & UExp(1)) != 0;
				cswap(r0, r1, bit);
				r1 *= r0;
				r0 *= r0;
				cswap(r0, r1, bit);
			}
		} else {
			constexpr std::size_t total_bits = static_cast<std::size_t>(ExpType::bits);

			for (std::size_t i = total_bits; i-- > 0; ) {
				const bool bit = exponent.get_bit(i);
				cswap(r0, r1, bit);
				r1 *= r0;
				r0 *= r0;
				cswap(r0, r1, bit);
			}
		}

		return r0;
	}

	constexpr FpkBinaryImpl inv_ct() const{
		if(ct_is_zero())
			throw std::domain_error("div by 0 in FpkBinaryImpl<2,k>");

		constexpr BigInt<k> exp = BigInt<k>::max() - BigInt<k>(1);
		return pow_ct(exp);
	}

private:
	std::array<std::uint64_t, word_count> words_{};

	static constexpr std::uint64_t top_word_mask() noexcept{
		constexpr std::size_t rem = k % 64;
		if constexpr(rem == 0) return ~0ULL;
		else return (1ULL << rem) - 1ULL;
	}

	static constexpr std::array<std::uint64_t, word_count> get_irred_words() noexcept{
		std::array<std::uint64_t, word_count> res{};
		const auto& irred = IrreduciblePolynomial::value;
		for(int i = 0; i < k; ++i){
			if(irred[i].value() == 1){
				res[i / 64] |= (1ULL << (i % 64));
			}
		}
		return res;
	}

	// 1 bitshift into left and reduce modulo irreducible polynomial
	constexpr void shift_left_and_reduce() noexcept{
		const bool msb = ((words_[(k - 1) / 64] >> ((k - 1) % 64)) & 1ULL) != 0;
		const std::uint64_t mask = BigInt<k>::ct_mask(msb);
		std::uint64_t carry = 0;

		for (std::size_t i = 0; i < word_count; ++i) {
			std::uint64_t next_carry = words_[i] >> 63;
			words_[i] = (words_[i] << 1) | carry;
			carry = next_carry;
		}

		words_[word_count - 1] &= top_mask_;

		for (std::size_t i = 0; i < word_count; ++i) {
			words_[i] ^= (irred_words_[i] & mask);
		}
	}

	static constexpr std::uint64_t top_mask_ = top_word_mask();
	static constexpr std::array<std::uint64_t, word_count> irred_words_ = 
		get_irred_words();
};

} // namespace field

template<auto p, int k, typename IP = AutoIrreducible<p,k>>
//requires(utils::is_prime(p))
inline std::ostream& operator<<(std::ostream& os, const field::FpkImpl<p,k,IP>& x){
	for(std::size_t i = 0; i < k; ++i){
		if(i > 0) os << ' ';
		os << x[i];
	}
	return os;
}

template<auto p, int k, typename IP>
requires(p==2 && k > 1)
inline std::ostream& operator<<(std::ostream& os, const field::FpkBinaryImpl<p,k,IP>& x){
	for(std::size_t i = 0; i < k; ++i){
		if(i > 0) os << ' ';
		os << x[i];
	}
	return os;
}

template<auto p, std::size_t N>
//requires(utils::is_prime(p))
inline std::ostream& operator<<(std::ostream& os, const std::array<Fp<p>,N>& x){
	os << '[';
	for(std::size_t i = 0; i < N; ++i){
		if(i > 0) os << ", ";
		os << x[i];
	}
	return os << ']';
}

