
#=
DSTBuffer

Per-thread container for all temporary memory and FFTW plans required
to compute DST-I transforms without allocations.

Each Julia thread must exclusively use its own DSTBuffer.
=#

struct DSTBuffer

    plan::FFTW.r2rFFTWPlan
    real_buf::Vector{Float64}
    imag_buf::Vector{Float64}
    temp_in::Vector{Float64}
    temp_out::Vector{Float64}
    real_view::Vector{Float64}
    imag_view::Vector{Float64}
end

#=
DST_BUFFERS

One DSTBuffer per Julia thread.

Purpose:
- eliminate allocations inside DST routines
- allow thread-safe parallel execution
- reuse FFTW plans and work arrays across time steps
=#

const DST_BUFFERS = [DSTBuffer(
    FFTW.plan_r2r(zeros(Float64, dim), FFTW.RODFT00, flags=FFTW.PATIENT),
    Vector{Float64}(undef, dim),
    Vector{Float64}(undef, dim),
    Vector{Float64}(undef, dim),
    Vector{Float64}(undef, dim),
    Vector{Float64}(undef, dim),
    Vector{Float64}(undef, dim)) 
for _ in 1:Threads.nthreads()]


const DST_BUFFERS2D = [(
    plan = FFTW.plan_r2r(zeros(Float64, (dim, dim)), FFTW.RODFT00, flags=FFTW.PATIENT),
    R_matrix = Matrix{Float64}(undef, dim, dim),
    I_matrix = Matrix{Float64}(undef, dim, dim))
for _ in 1:Threads.nthreads()]

#=
P_BUFFERS

Per-thread buffers used to store |u|² (power density) or similar real fields.

Typically used in:
- power computations
- accumulation of beam intensities
=#

const P_BUFFERS = [Matrix{Float64}(undef, dim, dim) for _ in 1:Threads.nthreads()]

#=
PHI_BUFFERS

Per-thread buffers for the nonlocal potential φ(x,y).

Used to store φ after solving the elliptic equation in spectral space.
=#

const PHI_BUFFERS = [Matrix{Float64}(undef, dim, dim) for _ in 1:Threads.nthreads()]

#=
PHI_BUFFERS_BEAM

Auxiliary per-thread buffers for beam-wise φ contributions.

Useful when computing φ as a sum over multiple beams.
=#

const PHI_BUFFERS_BEAM = [Matrix{Float64}(undef, dim, dim) for _ in 1:Threads.nthreads()]

#=
E_BUFFERS

Per-thread buffers used in energy-related computations.

Fields:
- dst_u : spectral representation of u
- w     : real-space workspace (typically |u|² or intermediate field)
=#

const E_BUFFERS = [(
    dst_u = Matrix{ComplexF64}(undef, dim, dim), 
    w = Matrix{Float64}(undef, dim, dim)) 
for _ in 1:Threads.nthreads()]

const H_BUFFERS = [(
    dst_u = Matrix{ComplexF64}(undef, dim, dim),
    phi = Matrix{Float64}(undef, dim, dim),
    w = Matrix{Float64}(undef, dim, dim))
for _ in 1:Threads.nthreads()]

#=
GRAD_BUFFERS

Per-thread buffers for gradient-related quantities.

Typically used in:
- virial identities
- momentum or width diagnostics
=#

const GRAD_BUFFERS = [(
    dst_u = Matrix{ComplexF64}(undef, dim, dim),
    w = Matrix{Float64}(undef, dim, dim))
for _ in 1:Threads.nthreads()]

#=
I_BUFFERS

Per-thread buffers for intermediate elliptic solves.

Fields:
- dst_phi : spectral representation of φ
- w       : real-space workspace
=#

const I_BUFFERS = [(
    dst_phi = Matrix{Float64}(undef, dim, dim),
    w = Matrix{Float64}(undef, dim, dim)) 
for _ in 1:Threads.nthreads()]

#=
N_BUFFERS

Per-thread buffers used in the nonlinear step.

Fields:
- exp_phi : exp(i * γ * φ), reused across beams
- w       : workspace for |u|² accumulation
=#

const N_BUFFERS = [(
    exp_phi = Matrix{ComplexF64}(undef, dim, dim),
    w = Matrix{Float64}(undef, dim, dim)) 
for _ in 1:Threads.nthreads()]

#=
LT_BUFFERS

Global buffer for Lie–Trotter compositions.

Note:
- Not thread-local
- Should only be used in serial contexts or carefully protected
=#

const LINEAR_BUFFERS = [Vector{ComplexF64}(undef, dim) for _ in 1:Threads.nthreads()]

const MC_BUFFERS = [(
    mc_1 = Matrix{ComplexF64}(undef, dim, dim),
    mc_2 = Matrix{ComplexF64}(undef, dim, dim)) 
for _ in 1:Threads.nthreads()]

const MCR_BUFFERS = [(
    mc = Matrix{ComplexF64}(undef, dim, dim),
    mr = Matrix{Float64}(undef, dim, dim)) 
for _ in 1:Threads.nthreads()]