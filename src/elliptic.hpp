#pragma once

#include<stdexcept>
#include<utility>
#include<iostream>

using namespace field;

namespace crypto{

template<typename Field> class EllipticCurveGeneral;
template<typename Field> class EllipticCurveBinary;
template<typename Field> class EllipticCurveChar3;

template<typename Field>
class Point{
public:
	constexpr Point() noexcept = default;

	constexpr bool is_infinity() const noexcept{
		return infinity_;
	}

	constexpr const Field& x() const{
		if(infinity_) 
			throw std::logic_error("point at inf has not affine x-coord");
		return x_;
	}
	constexpr const Field& y() const{
		if(infinity_) 
			throw std::logic_error("point at inf has not affine y-coord");
		return y_;
	}

	friend constexpr bool operator==(
			const Point& lhs,
			const Point& rhs) noexcept{
		if(lhs.infinity_ || rhs.infinity_){
			return lhs.infinity_ == rhs.infinity_;
		}
		return lhs.x_ == rhs.x_ && lhs.y_ == rhs.y_;
	}

	friend constexpr bool operator!=(
			const Point& lhs,
			const Point& rhs) noexcept{
		return !(lhs==rhs);
	}

	static constexpr void cswap(Point& a, Point& b, bool swap) noexcept{
			Field::cswap(a.x_, b.x_, swap);
			Field::cswap(a.y_, b.y_, swap);
			const std::uint64_t mask = BigInt<64>::ct_mask(swap);
			const std::uint64_t diff = mask & (static_cast<std::uint64_t>(a.infinity_) ^ static_cast<std::uint64_t>(b.infinity_));
			a.infinity_ = static_cast<bool>(static_cast<std::uint64_t>(a.infinity_) ^ diff);
			b.infinity_ = static_cast<bool>(static_cast<std::uint64_t>(b.infinity_) ^ diff);
		}

		static constexpr Point select(
				const Point& when_true, const Point& when_false, bool cond) noexcept{
			Point res;
			res.x_ = Field::select(when_true.x_, when_false.x_, cond);
			res.y_ = Field::select(when_true.y_, when_false.y_, cond);
			const std::uint64_t mask = BigInt<64>::ct_mask(cond);
			const std::uint64_t inf_false = static_cast<std::uint64_t>(when_false.infinity_);
			const std::uint64_t inf_true  = static_cast<std::uint64_t>(when_true.infinity_);
			res.infinity_ = static_cast<bool>(inf_false ^ (mask & (inf_true ^ inf_false)));
			return res;
		}

		constexpr bool ct_eq(const Point& rhs) const noexcept{
			const bool both_inf = infinity_ & rhs.infinity_;
			const bool neither_inf = (!infinity_) & (!rhs.infinity_);
			return both_inf | (neither_inf & x_.ct_eq(rhs.x_) & y_.ct_eq(rhs.y_));
		}

private:
	Field x_{};
	Field y_{};
	bool infinity_{true};

	constexpr Point(Field x, Field y)
		: x_(std::move(x)), y_(std::move(y)), infinity_(false) {}

	friend class EllipticCurveGeneral<Field>;
	friend class EllipticCurveBinary<Field>;
	friend class EllipticCurveChar3<Field>;
};

template<typename Field>
inline std::ostream& operator<<(std::ostream& os, const Point<Field>& p){
	if(p.is_infinity()) return os << "infinity";
	return os << "(" << p.x() << ", " << p.y() << ")";
}

template<typename Field, auto Char = Field::characteristic>
struct EllipticCurveSelector{
	using type = EllipticCurveGeneral<Field>;
};

template<typename Field, auto Char>
requires(Char==2)
struct EllipticCurveSelector<Field,Char>{
	using type = EllipticCurveBinary<Field>;
};

template<typename Field>
using EllipticCurve = typename EllipticCurveSelector<Field>::type;


// implementation for p > 3
template<typename Field>
class EllipticCurveGeneral{
	static_assert(Field::characteristic > 3, "general short Weistrass requires characteristic p > 3");
public:
	constexpr EllipticCurveGeneral(Field a, Field b) : a_(std::move(a)), b_(std::move(b)){
		if(Field(4) * a_ * a_ * a_ + Field(27) * b_ * b_ == Field(0))
			throw std::invalid_argument("singular elliptic curve: 4a^3 + 27b^2 = 0");
	}

	constexpr const Field& a() const noexcept {return a_;}
	constexpr const Field& b() const noexcept {return b_;}

	constexpr Point<Field> infinity() const noexcept {return Point<Field>{};}

	constexpr Point<Field> point(Field x, Field y) const{
		Point<Field> result(std::move(x), std::move(y));
		if(!is_on_curve(result))
			throw std::invalid_argument("point does not belong to this curve");
		return result;
	}

	constexpr bool is_on_curve(const Point<Field>& p) const noexcept{
		if(p.infinity_) return true;
		return p.y_ * p.y_ == p.x_ * p.x_ * p.x_ + a_ * p.x_ + b_;
	}

	constexpr Point<Field> neg(const Point<Field>& p) const{
		if(p.infinity_) return p;
		return Point<Field>(p.x_, -p.y_);
	}

	constexpr Point<Field> add(const Point<Field>& p, const Point<Field>& q) const{
		if(p.infinity_) return q;
		if(q.infinity_) return p;

		const Field zero(0);
		Field lambda(0);

		if(p.x_ == q.x_){
			if(p.y_ + q.y_ == zero) return infinity();
			lambda = (Field(3) * p.x_ * p.x_ + a_) / (Field(2) * p.y_);
		}
		else{
			lambda = (q.y_ - p.y_) / (q.x_ - p.x_);
		}

		const Field rx = lambda * lambda - p.x_ - q.x_;
		const Field ry = lambda * (p.x_ - rx) - p.y_;

		return Point<Field>(rx,ry);
	}

	constexpr Point<Field> sub(const Point<Field>& p, const Point<Field>& q) const{
		return add(p,neg(q));
	}

	// double and add method
	constexpr Point<Field> mul(const Point<Field>& p, std::uint64_t scalar) const{
		Point<Field> result = infinity();
		Point<Field> base = p;

		while(scalar > 0){
			if(scalar & 1ULL) result = add(result, base);
			scalar >>= 1ULL;
			if(scalar > 0) base = add(base, base);
		}

		return result;
	}

	constexpr bool operator==(const EllipticCurve<Field>& rhs) const noexcept{
		return (a_==rhs.a_ && b_==rhs.b_);
	}

	constexpr Point<Field> add_ct(const Point<Field>& p, const Point<Field>& q) const {
		const bool p_inf = p.infinity_;
		const bool q_inf = q.infinity_;
		const bool same_x = p.x_.ct_eq(q.x_);
		const bool same_y = p.y_.ct_eq(q.y_);

		const bool is_double = (!p_inf) & (!q_inf) & same_x & same_y;
		const bool is_inverse_or_y0 = (!p_inf) & (!q_inf) & same_x & (p.y_ + q.y_).ct_is_zero();

		const Field one(1);

		// P != +-Q
		const Field num_add = q.y_ - p.y_;
		const Field den_add = q.x_ - p.x_;
		const Field den_add_safe = Field::select(one, den_add, den_add.ct_is_zero());

		// P == Q
		const Field num_dbl = Field(3) * p.x_ * p.x_ + a_;
		const Field den_dbl = Field(2) * p.y_;
		const Field den_dbl_safe = Field::select(one, den_dbl, den_dbl.ct_is_zero());

		const Field num = Field::select(num_dbl, num_add, is_double);
		const Field den = Field::select(den_dbl_safe, den_add_safe, is_double);

		const Field lambda = num / den;
		const Field rx = lambda * lambda - p.x_ - q.x_;
		const Field ry = lambda * (p.x_ - rx) - p.y_;

		Point<Field> res(rx, ry);
		res = Point<Field>::select(infinity(), res, is_inverse_or_y0);
		res = Point<Field>::select(p, res, q_inf);
		res = Point<Field>::select(q, res, p_inf);
		return res;
	}

	template<typename ScalarType = std::uint64_t>
	constexpr Point<Field> mul_ct(const Point<Field>& p, const ScalarType& scalar) const {
		Point<Field> r0 = infinity();
		Point<Field> r1 = p;

		if constexpr (std::is_integral_v<ScalarType>){
			using UScalar = std::make_unsigned_t<ScalarType>;
			const UScalar k = static_cast<UScalar>(scalar);
			constexpr std::size_t total_bits = sizeof(UScalar) * 8;

			for (std::size_t i = total_bits; i-- > 0; ) {
				const bool bit = ((k >> i) & UScalar(1)) != 0;
				Point<Field>::cswap(r0, r1, bit);
				r1 = add_ct(r0, r1);
				r0 = add_ct(r0, r0);
				Point<Field>::cswap(r0, r1, bit);
			}
		}
		else{
			constexpr std::size_t total_bits = static_cast<std::size_t>(ScalarType::bits);

			for (std::size_t i = total_bits; i-- > 0; ) {
				const bool bit = scalar.get_bit(i);
				Point<Field>::cswap(r0, r1, bit);
				r1 = add_ct(r0, r1);
				r0 = add_ct(r0, r0);
				Point<Field>::cswap(r0, r1, bit);
			}
		}

		return r0;
	}

private:
	Field a_;
	Field b_;

};

template<typename Field>
class EllipticCurveBinary{
	static_assert(Field::characteristic==2, "binary field should have char=2");
public:
	constexpr EllipticCurveBinary(Field a, Field b) 
			: a_(std::move(a)), b_(std::move(b)){
		if(b_ == Field(0)) throw std::invalid_argument("b cannot be 0");
	}

	constexpr const Field& a() const noexcept {return a_;}
	constexpr const Field& b() const noexcept {return b_;}

	constexpr Point<Field> infinity() const noexcept {return Point<Field>{};}

	constexpr Point<Field> point(Field x, Field y) const{
		Point<Field> result(std::move(x), std::move(y));
		if(!is_on_curve(result)) throw std::invalid_argument("point not on the curve");
		return result;
	}

	constexpr bool is_on_curve(const Point<Field>& p) const noexcept{
		if(p.infinity_) return true;
		return p.y_ * p.y_ + p.x_ * p.y_ == p.x_ * p.x_ * p.x_ + a_ * p.x_ * p.x_ + b_;
	}

	constexpr Point<Field> neg(const Point<Field>& p) const{
		if(p.infinity_) return p;
		return Point<Field>(p.x_, p.x_ + p.y_);
	}

	constexpr Point<Field> add(const Point<Field>& p, const Point<Field>& q) const{
		if(p.infinity_) return q;
		if(q.infinity_) return p;

		if(p.x_ == q.x_){
			if(p.y_ != q.y_ || p.x_ == Field(0)) return infinity();
		}

		Field lambda(0);
		Field rx, ry;

		if(p == q){
			lambda = p.x_ + p.y_ / p.x_;
			rx = lambda * lambda + lambda + a_;
			ry = p.x_ * p.x_ + (lambda + Field(1)) * rx;
		}
		else{
			lambda = (p.y_ + q.y_) / (p.x_ + q.x_);
			rx = lambda * lambda + lambda + p.x_ + q.x_ + a_;
			ry = lambda * (p.x_ + rx) + rx + p.y_;
		}

		return Point<Field>(rx,ry);
	}

	constexpr Point<Field> sub(const Point<Field>& p, const Point<Field>& q) const{
		return add(p, neg(q));
	}

	constexpr Point<Field> mul(const Point<Field>& p, std::uint64_t scalar) const{
		Point<Field> result = infinity();
		Point<Field> base = p;

		while(scalar > 0){
			if(scalar & 1ULL) result = add(result, base);
			scalar >>= 1ULL;
			if(scalar > 0) base = add(base,base);
		}

		return result;
	}

	constexpr bool operator==(const EllipticCurve<Field>& rhs) const noexcept{
		return (a_==rhs.a_ && b_==rhs.b_);
	}

	constexpr Point<Field> add_ct(const Point<Field>& p, const Point<Field>& q) const{
		const bool p_inf = p.infinity_;
		const bool q_inf = q.infinity_;
		const bool same_x = p.x_.ct_eq(q.x_);
		const bool same_y = p.y_.ct_eq(q.y_);

		const bool is_inf_res = (!p_inf) & (!q_inf) & same_x & ((!same_y) | p.x_.ct_is_zero());
		const bool is_double  = (!p_inf) & (!q_inf) & same_x & same_y & (!p.x_.ct_is_zero());

		const Field one(1);

		// P == Q
		const Field px_safe = Field::select(one, p.x_, p.x_.ct_is_zero());
		const Field lam_dbl = p.x_ + p.y_ / px_safe;
		const Field rx_dbl = lam_dbl * lam_dbl + lam_dbl + a_;
		const Field ry_dbl = p.x_ * p.x_ + (lam_dbl + one) * rx_dbl;

		// Wzór dla dodawania P != +-Q
		const Field den_add = p.x_ + q.x_;
		const Field den_add_safe = Field::select(one, den_add, den_add.ct_is_zero());
		const Field lam_add = (p.y_ + q.y_) / den_add_safe;
		const Field rx_add = lam_add * lam_add + lam_add + p.x_ + q.x_ + a_;
		const Field ry_add = lam_add * (p.x_ + rx_add) + rx_add + p.y_;

		const Field rx = Field::select(rx_dbl, rx_add, is_double);
		const Field ry = Field::select(ry_dbl, ry_add, is_double);

		Point<Field> res(rx, ry);
		res = Point<Field>::select(infinity(), res, is_inf_res);
		res = Point<Field>::select(p, res, q_inf);
		res = Point<Field>::select(q, res, p_inf);
		return res;
	}

	template<typename ScalarType = std::uint64_t>
	constexpr Point<Field> mul_ct(const Point<Field>& p, const ScalarType& scalar) const{
		Point<Field> r0 = infinity();
		Point<Field> r1 = p;

		if constexpr (std::is_integral_v<ScalarType>){
			using UScalar = std::make_unsigned_t<ScalarType>;
			const UScalar k = static_cast<UScalar>(scalar);
			constexpr std::size_t total_bits = sizeof(UScalar) * 8;

			for (std::size_t i = total_bits; i-- > 0; ) {
				const bool bit = ((k >> i) & UScalar(1)) != 0;
				Point<Field>::cswap(r0, r1, bit);
				r1 = add_ct(r0, r1);
				r0 = add_ct(r0, r0);
				Point<Field>::cswap(r0, r1, bit);
			}
		}
		else{
			constexpr std::size_t total_bits = static_cast<std::size_t>(ScalarType::bits);

			for (std::size_t i = total_bits; i-- > 0; ) {
				const bool bit = scalar.get_bit(i);
				Point<Field>::cswap(r0, r1, bit);
				r1 = add_ct(r0, r1);
				r0 = add_ct(r0, r0);
				Point<Field>::cswap(r0, r1, bit);
			}
		}

		return r0;
	}

private:
	Field a_;
	Field b_;

};


} // namespace crypto
