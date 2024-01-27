#include <vector>
#include <cmath>
#include <limits>

template<class T>
struct Aggregate {
    double mean;
    double stddev;
    double count;
    T max;
    T min;

    Aggregate(std::vector<T> data);
};

template<class T>
Aggregate<T>::Aggregate(std::vector<T> data) {
  this->count = data.size();
  this->min = std::numeric_limits<T>::max();
  this->max = std::numeric_limits<T>::min();

  T sum;
  T sum2;

  for (const auto &d : data) {
    sum += d;
    sum2 += d * d;

    if (d > this->max) {
      this->max = d;
    }

    if (d < this->min) {
      this->min = d;
    }
  }

  this->mean = sum/(double)this->count;
  this->stddev = std::sqrt(sum2/(double)this->count - this->mean * this->mean);
}
