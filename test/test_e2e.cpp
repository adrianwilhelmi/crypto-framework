#include"fp.hpp"
#include"fpk.hpp"
#include"elliptic.hpp"
#include"bigint.hpp"
#include"test_framework.hpp"
#include"serializer.hpp"

static constexpr BigInt<3> five(5);

struct Polynomial163{
	static constexpr std::array<Fp<2>, 164> value = []() {
		std::array<Fp<2>, 164> arr{};
		arr[163] = 1;
		arr[7] = 1;
		arr[6] = 1;
		arr[3] = 1;
		arr[0] = 1;
		return arr;
	}();
};

struct P5{
	static constexpr std::array<Fp<five>, 4> value = []() {
		std::array<Fp<five>, 4> arr{};
		arr[3] = 1;
		arr[1] = 1;
		arr[0] = 1;
		return arr;
	}();
};

void test_e2e(){
	constexpr BigInt<2> two(2);
	using Field163 = Fpk<two,163,Polynomial163>;

	Field163 a{1};
	Field163 b{1};
	crypto::EllipticCurve<Field163> curve(a,b);

	Field163 x;
	x[1] = 1;
	x[2] = 1;

	Field163 y = ser::deserialize<Field163>(
		"0x182d615946272a2282b6c436afce2ccf272a307803000000", 
		ser::Encoding::Base16
	);

	crypto::Point<Field163> point = curve.point(x,y);

    for (auto enc : {ser::Encoding::Base10, ser::Encoding::Base16, ser::Encoding::Base64}) {
		std::string point_str = ser::serialize(point, enc);
		std::cout << point_str << "\n";

		auto restored = ser::deserialize_point<Field163>(curve, point_str, enc);
		ASSERT_EQ(restored, point);
	}


	std::cout << "\n";
	using F = Fpk<five,3,P5>;
	F a5 = 1;
	F b5 = 2;

	F x5;
	x5[2] = 2;

	F y5;
	y5[0] = 2;
	y5[1] = 1;
	y5[2] = 2;

	crypto::EllipticCurve<F> curve5(a5,b5);
	crypto::Point<F> p5 = curve5.point(x5,y5);

    for (auto enc : {ser::Encoding::Base10, ser::Encoding::Base16, ser::Encoding::Base64}) {
		std::string point_str = ser::serialize(p5, enc);
		std::cout << point_str << "\n";

		auto restored = ser::deserialize_point<F>(curve5, point_str, enc);
		ASSERT_EQ(restored, p5);
	}

}
