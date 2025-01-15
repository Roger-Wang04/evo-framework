#include <cmath>
#include <concepts>
#include <iomanip>
#include <limits>
#include <ostream>
#include <vector>

template <class T>
concept arithmetic = std::integral<T> || std::floating_point<T>;

template <arithmetic T>
struct Aggregate {
  double mean;
  double stddev;
  std::size_t count;
  T max;
  std::size_t max_idx;
  T min;

  Aggregate(const std::vector<T> &data);

  friend std::ostream &operator<<(std::ostream &os, const Aggregate &agg) {
    os << std::setprecision(3) << "Max: " << agg.max
       << ", "
          "Min: "
       << agg.min
       << ", "
          "Mean: "
       << agg.mean << " ± " << agg.stddev;
    return os;
  }
};

template <arithmetic T>
Aggregate<T>::Aggregate(const std::vector<T> &data) {
  count = data.size();
  min = std::numeric_limits<T>::max();
  max = std::numeric_limits<T>::min();

  T sum(0);
  T sum2(0);

  for (std::size_t i = 0; i < data.size(); i++) {
    const auto &d = data[i];

    sum += d;
    sum2 += d * d;

    if (d > max) {
      max = d;
      max_idx = i;
    }

    if (d < min) {
      min = d;
    }
  }

  mean = sum / (double)count;
  stddev = std::sqrt(sum2 / (double)count - mean * mean);
}
