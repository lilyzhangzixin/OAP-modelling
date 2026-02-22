#pragma once
#include <array>
#include <complex>

struct Params;

std::array<std::complex<double>,6> computeEBIntegrals(Params& params);
