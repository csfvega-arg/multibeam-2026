module DSTBuffers

using FFTW

export DSTBuffer, create_dst_buffers

#= struct DSTBuffer
    plan::FFTW.r2rFFTWPlan
    real_buf::Vector{Float64}
    imag_buf::Vector{Float64}
    temp_in::Vector{Float64}
    temp_out::Vector{Float64}
    real_view::Vector{Float64}
    imag_view::Vector{Float64}
end =#

struct DSTBuffer
    plan::FFTW.r2rFFTWPlan
    real_buf::Vector{Float64}
    imag_buf::Vector{Float64}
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
        Vector{Float64}(undef, dim)
    ) for _ in 1:nthreads]
end

end

struct DSTPlan
    plan::FFTW.r2rFFTWPlan
end

function DSTPlan(n,m)
    A = zeros(n,m)
    p = plan_r2r(A,(FFTW.RODFT00,FFTW.RODFT00))
    DSTPlan(p)
end