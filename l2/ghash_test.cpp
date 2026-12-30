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
#include"ghash.hpp"

std::vector<std::uint8_t> hex_to_bytes(std::string_view hex) {
    std::vector<std::uint8_t> out;
    out.reserve(hex.size() / 2);
    auto nibble = [](char c) -> std::uint8_t {
        if (c >= '0' && c <= '9') return static_cast<std::uint8_t>(c - '0');
        if (c >= 'a' && c <= 'f') return static_cast<std::uint8_t>(c - 'a' + 10);
        return static_cast<std::uint8_t>(c - 'A' + 10);
    };
    for (std::size_t i = 0; i + 1 < hex.size(); i += 2) {
        out.push_back(static_cast<std::uint8_t>((nibble(hex[i]) << 4) | nibble(hex[i + 1])));
    }
    return out;
}

template<std::size_t N>
std::array<std::uint8_t, N> hex_to_array(std::string_view hex) {
    const auto vec = hex_to_bytes(hex);
    assert(vec.size() == N);
    std::array<std::uint8_t, N> arr{};
    std::copy(vec.begin(), vec.end(), arr.begin());
    return arr;
}

//  tests taken from NIST SP 800-38D 

int main() {
    // Test Case 1: 
	// 		H = 66e94bd4ef8a2c3b884cfa59ca342b2e, 
	// 		A = empty, 
	// 		C = empty
    {
        const auto H = hex_to_array<16>("66e94bd4ef8a2c3b884cfa59ca342b2e");
        const auto expected = hex_to_array<16>("00000000000000000000000000000000");
        assert(ghash(H, {}, {}) == expected);
    }

    // Test Case 2: 
	// 		H = 66e94bd4ef8a2c3b884cfa59ca342b2e, 
	// 		1 block C, 
	// 		empty A
    {
        const auto H = hex_to_array<16>("66e94bd4ef8a2c3b884cfa59ca342b2e");
        const auto C = hex_to_bytes("0388dace60b6a392f328c2b971b2fe78");
        const auto expected = hex_to_array<16>("f38cbb1ad69223dcc3457ae5b6b0f885");
        assert(ghash(H, {}, C) == expected);
    }

    // Test Case 3:
    //		H = b83b533708bf535d0aa6e52980d53b78,
	// 		4 blocks C,
	// 		empty A
    {
        const auto H = hex_to_array<16>("b83b533708bf535d0aa6e52980d53b78");
        const auto C = hex_to_bytes(
            "42831ec2217774244b7221b784d0d49c"
            "e3aa212f2c02a4e035c17e2329aca12e"
            "21d514b25466931c7d8f6a5aac84aa05"
            "1ba30b396a0aac973d58e091473f5985"
        );
        const auto expected = hex_to_array<16>("7f1b32b81b820d02614f8895ac1d4eac");
        assert(ghash(H, {}, C) == expected);
    }

    // Test Case 4:
    //		H = b83b533708bf535d0aa6e52980d53b78,
	// 		4 blocks C + 20 bytes 
	// 		A (tests zero-padding on A)
    {
        const auto H = hex_to_array<16>("b83b533708bf535d0aa6e52980d53b78");
        const auto A = hex_to_bytes("feedfacedeadbeeffeedfacedeadbeefabaddad2");
        const auto C = hex_to_bytes(
            "42831ec2217774244b7221b784d0d49c"
            "e3aa212f2c02a4e035c17e2329aca12e"
            "21d514b25466931c7d8f6a5aac84aa05"
            "1ba30b396a0aac973d58e091"
        );
        const auto expected = hex_to_array<16>("698e57f70e6ecc7fd9463b7260a9ae5f");
        assert(ghash(H, A, C) == expected);
    }

	std::cout << "ok\n";
    return 0;
}
