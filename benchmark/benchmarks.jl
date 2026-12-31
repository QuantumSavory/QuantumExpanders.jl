using BenchmarkTools
using QuantumExpanders
using Random: Xoshiro

const SUITE = BenchmarkGroup()

H = uniformly_random_code_checkmatrix(0.5, 20; rng=Xoshiro(42))
SUITE["tensor_codes"] = BenchmarkGroup(["tensor_codes"])
SUITE["tensor_codes"]["dual_code"] = @benchmarkable dual_code($H)
