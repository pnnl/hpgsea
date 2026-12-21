#ifndef SAMPLE_INT_H
#define SAMPLE_INT_H

// dqrng_sample.h includes a boost header, but it is not provided by dqrng, so
// BH is added as a dependency for hpgsea

// [[Rcpp::depends(BH, dqrng)]]
#include <dqrng_generator.h>
#include <dqrng_sample.h>

dqrng::rng64_t global_rng = dqrng::generator();

// Sample 'size' integers without replacement from the range [0, n - 1].
// Although the dqrng C++ API offers the dqsample_int() function, it returns an
// Rcpp::IntegerVector, which is slower to update and index compared to
// std::vector<int>.
inline std::vector<int> sample_no_replace(dqrng::random_64bit_generator &rng,
                                          const int n,
                                          const int size)
{
  return dqrng::sample::sample<std::vector<int>, uint32_t>(
      rng, uint32_t(n), uint32_t(size), false, 0
  );
}

#endif // SAMPLE_INT_H
