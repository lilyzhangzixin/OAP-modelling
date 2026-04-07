#pragma once
#include <array>
#include <complex>

struct Params;


// Compute only the real part of Ex at the given Params state
double computeExRealIntegral(Params& params);

// Compute the real parts of Ex and Ez at the given Params state
std::array<double, 2> computeExEzRealIntegral(Params& params);
