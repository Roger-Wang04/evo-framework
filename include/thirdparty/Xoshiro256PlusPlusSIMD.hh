#pragma once

#include <array>
#include <cstdint>
#include <limits>

#include "thirdparty/vectorclass/vectormath_exp.h"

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

class Xoshiro256PlusPlusSIMD {
 public:
#ifdef __AVX512F__
  static constexpr std::size_t N_SIMD_RANDS = 8;
  using simd_type = Vec8uq;
  using simd_double_type = Vec8d;
#else
  static constexpr std::size_t N_SIMD_RANDS = 4;
  using simd_type = Vec4uq;
  using simd_double_type = Vec4d;
#endif

  using simd_state_type = std::array<simd_type, 4>;

  using serial_state_type = std::array<std::uint64_t, 4>;
  using result_type = std::uint64_t;

  [[nodiscard]] explicit Xoshiro256PlusPlusSIMD(std::uint64_t seed = DEFAULT_SEED) noexcept;

  constexpr result_type operator()() noexcept;

  void long_jump() noexcept;

  simd_double_type next_doubles_simd() noexcept;

  [[nodiscard]] static constexpr result_type min() noexcept;

  [[nodiscard]] static constexpr result_type max() noexcept;

 private:
  void init_jumped_simd_state() noexcept;

  simd_state_type simd_state_;
  serial_state_type serial_state_;
};

static inline Xoshiro256PlusPlusSIMD::simd_type next_internal_simd(
    Xoshiro256PlusPlusSIMD::simd_state_type &simd_state) noexcept;
static inline Xoshiro256PlusPlusSIMD::result_type next_internal_serial(
    Xoshiro256PlusPlusSIMD::serial_state_type &serial_state) noexcept;

template <class T>
static inline T rotl(const T x, int k) {
  return (x << k) | (x >> (64 - k));
}

//  This is the long-jump function for the generator. It is equivalent to
//      2^192 calls to next(); it can be used to generate 2^64 starting points,
//      from each of which jump() will generate 2^64 non-overlapping
//      subsequences for parallel distributed computations.
static std::array<Xoshiro256PlusPlusSIMD::result_type, 4> long_jump(
    const Xoshiro256PlusPlusSIMD::serial_state_type &initial_state) {
  static const Xoshiro256PlusPlusSIMD::result_type LONG_JUMP[] = {
      0x76e15d3efefdcbbf, 0xc5004e441c522fb3, 0x77710069854ee241,
      0x39109bb02acbe635};

  std::array<Xoshiro256PlusPlusSIMD::result_type, 4> local_state(initial_state);
  std::array<Xoshiro256PlusPlusSIMD::result_type, 4> temp({0, 0, 0, 0});

  for (const auto jump : LONG_JUMP) {
    for (std::size_t b = 0; b < 64; b++) {
      if (jump & Xoshiro256PlusPlusSIMD::result_type{1} << b) {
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

inline Xoshiro256PlusPlusSIMD::Xoshiro256PlusPlusSIMD(
    const std::uint64_t seed) noexcept {
  SplitMix64 split_mix(seed);

  serial_state_[0] = split_mix.next();
  serial_state_[1] = split_mix.next();
  serial_state_[2] = split_mix.next();
  serial_state_[3] = split_mix.next();

  init_jumped_simd_state();
}

inline constexpr Xoshiro256PlusPlusSIMD::result_type
Xoshiro256PlusPlusSIMD::operator()() noexcept {
  return next_internal_serial(serial_state_);
}

inline void Xoshiro256PlusPlusSIMD::long_jump() noexcept {
#ifdef __AVX512F__
  const serial_state_type last_jump_offset = {
    simd_state_[3][4],
    simd_state_[3][5],
    simd_state_[3][6],
    simd_state_[3][7]
  };
#else
  const serial_state_type last_jump_offset = {
    simd_state_[3][0],
    simd_state_[3][1],
    simd_state_[3][2],
    simd_state_[3][3]
  };
#endif

  // First jump serial state ahead from the latest jump point
  serial_state_ = ::long_jump(last_jump_offset);

  // Then the SIMD states
  init_jumped_simd_state();
}

inline void Xoshiro256PlusPlusSIMD::init_jumped_simd_state() noexcept {
  std::array<serial_state_type, N_SIMD_RANDS> serial_next_state_;

  serial_next_state_[0] = ::long_jump(serial_state_);
  serial_next_state_[1] = ::long_jump(serial_next_state_[0]);
  serial_next_state_[2] = ::long_jump(serial_next_state_[1]);
  serial_next_state_[3] = ::long_jump(serial_next_state_[2]);
#ifdef __AVX512F__
  serial_next_state_[4] = ::long_jump(serial_next_state_[3]);
  serial_next_state_[5] = ::long_jump(serial_next_state_[4]);
  serial_next_state_[6] = ::long_jump(serial_next_state_[5]);
  serial_next_state_[7] = ::long_jump(serial_next_state_[6]);
#endif

#ifdef __AVX512F__
  simd_state_ = {
    simd_type(serial_next_state_[0][0], serial_next_state_[0][1],
              serial_next_state_[0][2], serial_next_state_[0][3],
              serial_next_state_[4][0], serial_next_state_[4][1],
              serial_next_state_[4][2], serial_next_state_[4][3]),
    simd_type(serial_next_state_[1][0], serial_next_state_[1][1],
              serial_next_state_[1][2], serial_next_state_[1][3],
              serial_next_state_[5][0], serial_next_state_[5][1],
              serial_next_state_[5][2], serial_next_state_[5][3]),
    simd_type(serial_next_state_[2][0], serial_next_state_[2][1],
              serial_next_state_[2][2], serial_next_state_[2][3],
              serial_next_state_[6][0], serial_next_state_[6][1],
              serial_next_state_[6][2], serial_next_state_[6][3]),
    simd_type(serial_next_state_[3][0], serial_next_state_[3][1],
              serial_next_state_[3][2], serial_next_state_[3][3],
              serial_next_state_[7][0], serial_next_state_[7][1],
              serial_next_state_[7][2], serial_next_state_[7][3])
  };
#else
  simd_state_ = {
    simd_type(serial_next_state_[0][0], serial_next_state_[0][1],
              serial_next_state_[0][2], serial_next_state_[0][3]),
    simd_type(serial_next_state_[1][0], serial_next_state_[1][1],
              serial_next_state_[1][2], serial_next_state_[1][3]),
    simd_type(serial_next_state_[2][0], serial_next_state_[2][1],
              serial_next_state_[2][2], serial_next_state_[2][3]),
    simd_type(serial_next_state_[3][0], serial_next_state_[3][1],
              serial_next_state_[3][2], serial_next_state_[3][3])
  };
#endif
}

const Xoshiro256PlusPlusSIMD::simd_type DOUBLE_MASK{std::uint64_t{0x3FF} << 52};
const Xoshiro256PlusPlusSIMD::simd_double_type ONES{1.0};

inline Xoshiro256PlusPlusSIMD::simd_double_type
Xoshiro256PlusPlusSIMD::next_doubles_simd() noexcept {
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

inline constexpr Xoshiro256PlusPlusSIMD::result_type
Xoshiro256PlusPlusSIMD::min() noexcept {
  return std::numeric_limits<result_type>::lowest();
}

inline constexpr Xoshiro256PlusPlusSIMD::result_type
Xoshiro256PlusPlusSIMD::max() noexcept {
  return std::numeric_limits<result_type>::max();
}

static inline Xoshiro256PlusPlusSIMD::simd_type next_internal_simd(
    Xoshiro256PlusPlusSIMD::simd_state_type &simd_state) noexcept {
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

static inline Xoshiro256PlusPlusSIMD::result_type next_internal_serial(
    Xoshiro256PlusPlusSIMD::serial_state_type &serial_state) noexcept {
  const Xoshiro256PlusPlusSIMD::result_type result =
      rotl(serial_state[0] + serial_state[3], 23) + serial_state[0];

  const Xoshiro256PlusPlusSIMD::result_type t = serial_state[1] << 17;

  serial_state[2] ^= serial_state[0];
  serial_state[3] ^= serial_state[1];
  serial_state[1] ^= serial_state[2];
  serial_state[0] ^= serial_state[3];

  serial_state[2] ^= t;

  serial_state[3] = rotl(serial_state[3], 45);

  return result;
}
