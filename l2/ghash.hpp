#include<array>
#include<bit>
#include<cassert>
#include<cstdint>
#include<cstring>
#include<iomanip>
#include<iostream>
#include<span>
#include<vector>

#include"bigint.hpp"
#include"fp.hpp"
#include"fpk.hpp"

using field::Fp;
using field::Fpk;

struct GCMIrredPoly{
	static constexpr BigInt<2> p2{2};
	static constexpr std::array<Fp<p2>, 129> value = [](){
		std::array<Fp<p2>, 129> coeffs{};
		coeffs[128] = 1;
		coeffs[7] 	= 1;
		coeffs[2] 	= 1;
		coeffs[1] 	= 1;
		coeffs[0] 	= 1;
		return coeffs;
	}();
};

inline constexpr BigInt<2> two{2};
using GF2128 = Fpk<two, 128, GCMIrredPoly>;

constexpr std::uint8_t reverse_byte(std::uint8_t b) noexcept{
	b = static_cast<std::uint8_t>(((b & 0xF0U) >> 4) | ((b & 0x0FU) << 4));
	b = static_cast<std::uint8_t>(((b & 0xCCU) >> 2) | ((b & 0x33U) << 2));
	b = static_cast<std::uint8_t>(((b & 0xAAU) >> 1) | ((b & 0x55U) << 1));
	return b;
}

constexpr GF2128 gcm_block_to_gf2128(std::span<const std::uint8_t, 16> block) noexcept{
	GF2128 elem{};
	for(size_t byte_idx = 0; byte_idx < 16; ++byte_idx){
		const std::uint8_t rev = reverse_byte(block[byte_idx]);
		for(std::size_t bit = 0; bit < 8; ++bit){
			elem[byte_idx*8 + bit] = static_cast<int>((rev >> bit) & 1U);
		}
	}
	return elem;
}

constexpr std::array<std::uint8_t,16> gf2128_to_gcm_block(const GF2128& elem) noexcept{
	std::array<std::uint8_t,16> block{};
	for(std::size_t byte_idx = 0; byte_idx < 16; ++byte_idx){
		std::uint8_t rev = 0;
		for(std::size_t bit = 0; bit < 8; ++bit){
			const auto coeff = static_cast<std::uint8_t>(
				elem[byte_idx*8 + bit].value().get_word(0) & 1ULL
			);
			rev |= static_cast<std::uint8_t>(coeff << bit);
		}
		block[byte_idx] = reverse_byte(rev);
	}
	return block;
}

constexpr void ghash_update_padded(
		GF2128& X,
		const GF2128& H,
		std::span<const std::uint8_t> data) noexcept{
	const std::size_t full_blocks = data.size() / 16;
	for(std::size_t i = 0; i < full_blocks; ++i){
		const auto blk = data.subspan(i*16,16).first<16>();
		X += gcm_block_to_gf2128(blk);
		X *= H;
	}

	const std::size_t rem = data.size() % 16;
	if(rem>0){
		std::array<std::uint8_t,16> padded{};
		for(std::size_t i = 0; i < rem; ++i){
			padded[i] = data[full_blocks * 16 + i];
		}
		X += gcm_block_to_gf2128(padded);
		X *= H;
	}
}

// store 64bit int in big-endian byte order
constexpr void store_be64(std::span<std::uint8_t,8> dst, std::uint64_t val) noexcept{
	for(size_t i = 0; i < 8; ++i){
		dst[i] = static_cast<uint8_t>((val >> (56 - 8 * i)) & 0xFFULL);
	}
}

constexpr std::array<std::uint8_t,16> ghash(
		std::span<const std::uint8_t, 16> H_bytes,
		std::span<const std::uint8_t> A,
		std::span<const std::uint8_t> C) noexcept{
	const GF2128 H = gcm_block_to_gf2128(H_bytes);
	GF2128 X{};

	// S_1 .. S_m : padWithZeros(A);
	ghash_update_padded(X,H,A);

	// S_{m+1} .. S_{m+n} : padWithZeros(C);
	ghash_update_padded(X,H,C);

	// S_{m+n+1} : len_bits(A) || len_bit(C) 
	std::array<std::uint8_t, 16> len_block{};
	const std::uint64_t a_bits = static_cast<std::uint64_t>(A.size()) * 8ULL;
	const std::uint64_t c_bits = static_cast<std::uint64_t>(C.size()) * 8ULL;
	store_be64(std::span<std::uint8_t, 8>(len_block.data(), 8), a_bits);
	store_be64(std::span<std::uint8_t, 8>(len_block.data() + 8, 8), c_bits);

	X += gcm_block_to_gf2128(len_block);
	X *= H;

	return gf2128_to_gcm_block(X);
}

constexpr std::array<std::uint8_t, 16> gmac_ghash(
		std::span<const std::uint8_t, 16> H_bytes,
		std::span<const std::uint8_t> A) noexcept{
	return ghash(H_bytes, A, std::span<const std::uint8_t>{});
}
