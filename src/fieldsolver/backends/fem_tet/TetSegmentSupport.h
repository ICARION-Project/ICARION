// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

// Geometry-only certificates for rare final contact approaches. No field basis,
// coefficients, or sampling tolerances are involved. OpenSSL is already a core
// dependency; its integers let shared-face interval joins be compared exactly.
#include "core/types/Vec3.h"
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <memory>
#include <openssl/bn.h>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ICARION::fieldsolver::fem_tet::segment_detail {
inline void require_bn(int result) {
    if (result != 1)
        throw std::runtime_error("Native segment support exact arithmetic failed");
}
class Integer {
    std::unique_ptr<BIGNUM, decltype(&BN_free)> value_{BN_new(), BN_free};

  public:
    Integer() {
        if (!value_)
            throw std::runtime_error("Native segment support allocation failed");
    }
    Integer(const Integer& other) : value_(BN_dup(other.get()), BN_free) {
        if (!value_)
            throw std::runtime_error("Native segment support allocation failed");
    }
    Integer(Integer&&) noexcept = default;
    Integer& operator=(Integer other) noexcept {
        value_.swap(other.value_);
        return *this;
    }
    BIGNUM* get() {
        return value_.get();
    }
    const BIGNUM* get() const {
        return value_.get();
    }
    int sign() const {
        return BN_is_zero(get()) ? 0 : BN_is_negative(get()) ? -1 : 1;
    }
    Integer negative() const {
        Integer result(*this);
        BN_set_negative(result.get(), sign() > 0);
        return result;
    }
    static Integer one() {
        Integer result;
        require_bn(BN_one(result.get()));
        return result;
    }
    static Integer coordinate(double x) {
        static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);
        // Every finite binary64 coordinate times 2^1074 is an integer. One
        // common positive scale cancels from all determinant/root comparisons.
        const auto bits = std::bit_cast<std::uint64_t>(x);
        const auto exponent = (bits >> 52) & 0x7ff;
        if (exponent == 0x7ff)
            throw std::invalid_argument("Nonfinite native segment coordinate");
        const auto mantissa =
            (bits & ((std::uint64_t{1} << 52) - 1)) | (exponent ? std::uint64_t{1} << 52 : 0);
        std::array<unsigned char, 8> bytes{};
        for (unsigned i = 0; i < 8; ++i)
            bytes[7 - i] = static_cast<unsigned char>(mantissa >> (8 * i));
        Integer result;
        if (!BN_bin2bn(bytes.data(), bytes.size(), result.get()))
            throw std::runtime_error("Native segment support integer conversion failed");
        if (exponent)
            require_bn(BN_lshift(result.get(), result.get(), exponent - 1));
        BN_set_negative(result.get(), (bits >> 63) && !BN_is_zero(result.get()));
        return result;
    }
};
struct Fraction {
    Integer numerator;
    Integer denominator = Integer::one();
};
struct Interval {
    Fraction lower;
    Fraction upper{Integer::one(), Integer::one()};
};
using Point = std::array<Integer, 3>;
class Arithmetic {
    std::unique_ptr<BN_CTX, decltype(&BN_CTX_free)> context_{BN_CTX_new(), BN_CTX_free};

  public:
    Arithmetic() {
        if (!context_)
            throw std::runtime_error("Native segment support allocation failed");
    }
    Integer add(const Integer& a, const Integer& b) {
        Integer result;
        require_bn(BN_add(result.get(), a.get(), b.get()));
        return result;
    }
    Integer subtract(const Integer& a, const Integer& b) {
        Integer result;
        require_bn(BN_sub(result.get(), a.get(), b.get()));
        return result;
    }
    Integer multiply(const Integer& a, const Integer& b) {
        Integer result;
        require_bn(BN_mul(result.get(), a.get(), b.get(), context_.get()));
        return result;
    }
    int compare(const Fraction& a, const Fraction& b) {
        auto left = multiply(a.numerator, b.denominator);
        auto right = multiply(b.numerator, a.denominator);
        return BN_cmp(left.get(), right.get());
    }
    Point subtract(const Point& a, const Point& b) {
        return {subtract(a[0], b[0]), subtract(a[1], b[1]), subtract(a[2], b[2])};
    }
    Integer determinant(const Point& a, const Point& b, const Point& c) {
        return add(subtract(multiply(a[0], subtract(multiply(b[1], c[2]), multiply(b[2], c[1]))),
                            multiply(a[1], subtract(multiply(b[0], c[2]), multiply(b[2], c[0])))),
                   multiply(a[2], subtract(multiply(b[0], c[1]), multiply(b[1], c[0]))));
    }
    static Point point(const core::Vec3& p) {
        return {Integer::coordinate(p.x), Integer::coordinate(p.y), Integer::coordinate(p.z)};
    }
    // Certify that a rounded contact suffix needs no vacuum field: it lies
    // entirely inside one declared convex halfspace conductor. Endpoints of
    // each linear inequality suffice, and both are evaluated exactly.
    bool suffix_inside_conductor(const Point& a, const Point& b, const Fraction& from,
                                 const std::vector<std::array<double, 4>>& planes) {
        if (planes.empty() || planes.size() > 64)
            return false;
        const auto scale = Integer::coordinate(1.);
        auto side = [&](const Point& p, const std::array<double, 4>& plane) {
            Integer result;
            for (unsigned k = 0; k < 3; ++k)
                result = add(result, multiply(Integer::coordinate(plane[k]), p[k]));
            return subtract(result, multiply(Integer::coordinate(plane[3]), scale));
        };
        for (const auto& plane : planes) {
            if (plane[0] == 0. && plane[1] == 0. && plane[2] == 0.)
                return false;
            const auto start = side(a, plane), end = side(b, plane);
            const auto at_from = add(multiply(start, from.denominator),
                                     multiply(from.numerator, subtract(end, start)));
            if (end.sign() > 0 || at_from.sign() > 0)
                return false;
        }
        return true;
    }
    std::optional<Interval> clip(const std::array<Point, 4>& vertices, const Point& a,
                                 const Point& b) {
        const auto u = subtract(vertices[1], vertices[0]);
        const auto v = subtract(vertices[2], vertices[0]);
        const auto w = subtract(vertices[3], vertices[0]);
        const auto volume = determinant(u, v, w);
        if (!volume.sign())
            return std::nullopt;
        auto numerators = [&](const Point& p) {
            const auto q = subtract(p, vertices[0]);
            std::array<Integer, 4> n;
            n[1] = determinant(q, v, w);
            n[2] = determinant(u, q, w);
            n[3] = determinant(u, v, q);
            n[0] = subtract(subtract(subtract(volume, n[1]), n[2]), n[3]);
            if (volume.sign() < 0)
                for (auto& value : n)
                    value = value.negative();
            return n;
        };
        const auto start = numerators(a), end = numerators(b);
        Interval interval;
        // Barycentric numerators are affine along the segment. Intersect their
        // four nonnegative half-intervals with [0,1], without division/rounding.
        for (unsigned i = 0; i < 4; ++i) {
            if (start[i].sign() < 0 && end[i].sign() < 0)
                return std::nullopt;
            if (start[i].sign() < 0) {
                Fraction root{start[i].negative(), subtract(end[i], start[i])};
                if (compare(root, interval.lower) > 0)
                    interval.lower = std::move(root);
            } else if (end[i].sign() < 0) {
                Fraction root{start[i], subtract(start[i], end[i])};
                if (compare(root, interval.upper) < 0)
                    interval.upper = std::move(root);
            }
        }
        if (compare(interval.lower, interval.upper) > 0)
            return std::nullopt;
        return interval;
    }
};
} // namespace ICARION::fieldsolver::fem_tet::segment_detail
