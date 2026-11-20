module DSTBuffers

using FFTW

export DSTBuffer, create_dst_buffers

struct DSTBuffer
    plan::FFTW.r2rFFTWPlan
    real_buf::Vector{Float64}
    imag_buf::Vector{Float64}
    temp_in::Vector{Float64}
    temp_out::Vector{Float64}
    real_view::Vector{Float64}
    imag_view::Vector{Float64}
end

function create_dst_buffers(L::Int, nthreads::Int)
    dim = L - 1
    return [DSTBuffer(
        FFTW.plan_r2r(zeros(Float64, dim), FFTW.RODFT00, flags=FFTW.PATIENT),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),  
        Vector{Float64}(undef, dim)
    ) for _ in 1:nthreads]
end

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

end
