#ifndef SAMPLE_INT_H
#define SAMPLE_INT_H

// [[Rcpp::depends(BH, dqrng)]]
#include <dqrng_generator.h>
#include <dqrng_sample.h>
#include <stdint.h>

#ifndef UINT8_WIDTH
#  define UINT8_WIDTH 8
#endif

dqrng::rng64_t global_rng = dqrng::generator();

inline bool bits_test(uint8_t *bits,
                      const uint32_t i)
{
  uint8_t *byte = bits + (i / UINT8_WIDTH);
  const uint8_t mask = 1 << (i % UINT8_WIDTH);

  if (*byte & mask) {
    return true;
  }

  *byte |= mask;

  return false;
}

// Sample max_size integers from [0, n_genes - 1] without replacement
inline void sample_no_replace(uint32_t *prandom_indices,
                              dqrng::random_64bit_generator &rng,
                              uint8_t *pbits,
                              const int n_bytes,
                              const int n_genes,
                              const int max_size) {
  memset(pbits, 0, sizeof(pbits[0]) * n_bytes);

  for (int i = 0; i < max_size; ++i) {
    uint32_t val;

    do {
      val = rng(uint32_t(n_genes));
    } while (bits_test(pbits, val));

    prandom_indices[i] = val;
  }
}

#endif // SAMPLE_INT_H
