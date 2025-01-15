#pragma once

#include <array>
#include <cstdint>
#include <limits>

#include "thirdparty/vectorclass/vectormath_exp.h"

namespace Xoshiro256PlusPlusSIMD {
class SplitMix64 {
 public:
  SplitMix64(const std::uint64_t state) : state_(state) {}

  constexpr std::uint64_t next() {
    std::uint64_t z = (state_ += 0x9E3779B97F4A7C15);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EB;

    return (z ^ (z >> 31));
  }

 private:
  std::uint64_t state_;
};

constexpr std::uint64_t DEFAULT_SEED = 1234567890ULL;

class Xoshiro256PlusPlus {
 public:
  static constexpr std::size_t N_SIMD_RANDS = 4;
  using simd_type = Vec4uq;
  using simd_double_type = Vec4d;

  using simd_state_type = std::array<simd_type, 4>;
  using serial_state_type = std::array<std::uint64_t, 4>;
  using result_type = std::uint64_t;

  explicit Xoshiro256PlusPlus(std::uint64_t seed = DEFAULT_SEED) noexcept;

  result_type operator()() noexcept;

  void long_jump() noexcept;

  simd_double_type next_doubles_simd() noexcept;

  static constexpr result_type min() noexcept {
    return std::numeric_limits<result_type>::lowest();
  }

  static constexpr result_type max() noexcept {
    return std::numeric_limits<result_type>::max();
  }

 private:
  void init_jumped_simd_state() noexcept;

  simd_state_type simd_state_;
  serial_state_type serial_state_;
};

static inline Xoshiro256PlusPlus::simd_type next_internal_simd(
    Xoshiro256PlusPlus::simd_state_type &simd_state) noexcept;
static inline Xoshiro256PlusPlus::result_type next_internal_serial(
    Xoshiro256PlusPlus::serial_state_type &serial_state) noexcept;

template <class T>
static inline T rotl(const T x, int k) {
  return (x << k) | (x >> (64 - k));
}

//  This is the long-jump function for the generator. It is equivalent to
//      2^192 calls to next(); it can be used to generate 2^64 starting points,
//      from each of which jump() will generate 2^64 non-overlapping
//      subsequences for parallel distributed computations.
static std::array<Xoshiro256PlusPlus::result_type, 4> long_jump(
    const Xoshiro256PlusPlus::serial_state_type &initial_state) {
  static const Xoshiro256PlusPlus::result_type LONG_JUMP[] = {
      0x76e15d3efefdcbbf, 0xc5004e441c522fb3, 0x77710069854ee241,
      0x39109bb02acbe635};

  std::array<Xoshiro256PlusPlus::result_type, 4> local_state(initial_state);
  std::array<Xoshiro256PlusPlus::result_type, 4> temp({0, 0, 0, 0});

  for (const auto jump : LONG_JUMP) {
    for (std::size_t b = 0; b < 64; b++) {
      if (jump & Xoshiro256PlusPlus::result_type{1} << b) {
        temp[0] ^= local_state[0];
        temp[1] ^= local_state[1];
        temp[2] ^= local_state[2];
        temp[3] ^= local_state[3];
      }

      next_internal_serial(local_state);
    }
  }

  return temp;
}

inline Xoshiro256PlusPlus::Xoshiro256PlusPlus(const std::uint64_t seed) noexcept {
  SplitMix64 split_mix(seed);

  for (std::size_t i = 0; i < serial_state_.size(); ++i) {
    serial_state_[i] = split_mix.next();
  }

  init_jumped_simd_state();
}

inline Xoshiro256PlusPlus::result_type Xoshiro256PlusPlus::operator()() noexcept {
  return next_internal_serial(serial_state_);
}

inline void Xoshiro256PlusPlus::long_jump() noexcept {
  const serial_state_type last_jump_offset = {simd_state_[3][0], simd_state_[3][1],
                                              simd_state_[3][2], simd_state_[3][3]};

  // First jump serial state ahead from the latest jump point
  serial_state_ = ::Xoshiro256PlusPlusSIMD::long_jump(last_jump_offset);

  // Then the SIMD states
  init_jumped_simd_state();
}

inline void Xoshiro256PlusPlus::init_jumped_simd_state() noexcept {
  std::array<serial_state_type, N_SIMD_RANDS> serial_next_state_;

  serial_next_state_[0] = ::Xoshiro256PlusPlusSIMD::long_jump(serial_state_);
  serial_next_state_[1] = ::Xoshiro256PlusPlusSIMD::long_jump(serial_next_state_[0]);
  serial_next_state_[2] = ::Xoshiro256PlusPlusSIMD::long_jump(serial_next_state_[1]);
  serial_next_state_[3] = ::Xoshiro256PlusPlusSIMD::long_jump(serial_next_state_[2]);

  for (std::size_t i = 0; i < simd_state_.size(); ++i) {
    simd_state_[i] = simd_type(serial_next_state_[i][0], serial_next_state_[i][1],
                               serial_next_state_[i][2], serial_next_state_[i][3]);
  }
}

const Xoshiro256PlusPlus::simd_type DOUBLE_MASK{std::uint64_t{0x3FF} << 52};
const Xoshiro256PlusPlus::simd_double_type ONES{1.0};

inline Xoshiro256PlusPlus::simd_double_type
Xoshiro256PlusPlus::next_doubles_simd() noexcept {
  // This converts the unsigned 64 bit integer internal state to a uniform
  // double in [0, 1) (see https://prng.di.unimi.it/)
  union {
    simd_type result_packed_int;
    simd_double_type result_packed_double;
  };
  const simd_type next = next_internal_simd(simd_state_);

  result_packed_int = (next >> 12) | DOUBLE_MASK;

  // Currently we sampled from [1, 2). As we want to take the log of these
  // random number for the Box-Muller transform, we subtract by just slightly
  // below one such that we can't sample zero
  return result_packed_double - (ONES - 9e-15);
}

static inline Xoshiro256PlusPlus::simd_type next_internal_simd(
    Xoshiro256PlusPlus::simd_state_type &simd_state) noexcept {
  const auto result = rotl(simd_state[0] + simd_state[3], 23) + simd_state[0];

  const auto t = simd_state[1] << 17;

  simd_state[2] ^= simd_state[0];
  simd_state[3] ^= simd_state[1];
  simd_state[1] ^= simd_state[2];
  simd_state[0] ^= simd_state[3];

  simd_state[2] ^= t;

  simd_state[3] = rotl(simd_state[3], 45);

  return result;
}

static inline Xoshiro256PlusPlus::result_type next_internal_serial(
    Xoshiro256PlusPlus::serial_state_type &serial_state) noexcept {
  const Xoshiro256PlusPlus::result_type result =
      rotl(serial_state[0] + serial_state[3], 23) + serial_state[0];

  const Xoshiro256PlusPlus::result_type t = serial_state[1] << 17;

  serial_state[2] ^= serial_state[0];
  serial_state[3] ^= serial_state[1];
  serial_state[1] ^= serial_state[2];
  serial_state[0] ^= serial_state[3];

  serial_state[2] ^= t;

  serial_state[3] = rotl(serial_state[3], 45);

  return result;
}
}  // namespace Xoshiro256PlusPlusSIMD
