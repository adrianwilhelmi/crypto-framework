#include <iostream>
#include <iomanip>
#include "Fp.hpp"
#include "Fpk.hpp"
#include "F2k.hpp"
#include "EFp.hpp"
#include "EFpk.hpp"
#include "EF2k.hpp"

int main()
{
    Fp fp(hex_BigInt("0x30644e72e131a029b85045b68181585d97816a916871ca8d3c208c16d87cfd47"));
    Fp::Element a_fp = fp.undef(), b_fp = fp.undef();
    std::cin >> std::dec >> a_fp;
    std::cin >> std::hex >> b_fp;
    std::cout << std::dec << b_fp << "\n";
    std::cout << std::hex << a_fp << "\n\n";

    EFp efp(fp, fp.elem(1), fp.elem(1));
    EFp::Element a_efp = efp.elem_at_inf(), b_efp = efp.elem_at_inf();
    std::cin >> std::dec >> a_efp;
    std::cin >> std::hex >> b_efp;
    std::cout << std::dec << b_efp << "\n";
    std::cout << std::hex << a_efp << "\n\n";

    Fpk fpk(fp, Fpk::Polynomial({fp.elem(1), fp.elem(0), fp.elem(1)}));
    Fpk::Element a_fpk = fpk.undef(), b_fpk = fpk.undef();
    std::cin >> std::dec >> a_fpk;
    std::cin >> std::hex >> b_fpk;
    std::cout << std::dec << b_fpk << "\n";
    std::cout << std::hex << a_fpk << "\n\n";

    EFpk efpk(fpk,
        fpk.elem(0),
        fpk.hex(
            "0x2b149d40ceb8aaae81be18991be06ac3b5b4c5e559dbefa33267e6dc24a138e5;"
            "0x009713b03af0fed4cd2cafadeed8fdf4a74fa084e52d1852e4a2bd0685c315d2"
        )
    );
    EFpk::Element a_efpk = efpk.elem_at_inf(), b_efpk = efpk.elem_at_inf();
    std::cin >> std::dec >> a_efpk;
    std::cin >> std::hex >> b_efpk;
    std::cout << std::dec << b_efpk << "\n";
    std::cout << std::hex << a_efpk << "\n\n";

    F2k f2k({0b11001001, 0, 1UL << (163 - 128)});
    F2k::Element a_f2k = f2k.undef(), b_f2k = f2k.undef();
    std::cin >> std::dec >> a_f2k;
    std::cin >> std::hex >> b_f2k;
    std::cout << std::dec << b_f2k << "\n";
    std::cout << std::hex << a_f2k << "\n\n";

    EF2k ef2k(f2k, f2k.elem(1), f2k.elem(1));
    EF2k::Element a_ef2k = ef2k.elem_at_inf(), b_ef2k = ef2k.elem_at_inf();
    std::cin >> std::dec >> a_ef2k;
    std::cin >> std::hex >> b_ef2k;
    std::cout << std::dec << b_ef2k << "\n";
    std::cout << std::hex << a_ef2k << "\n";

    return 0;
}