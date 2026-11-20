######################## DST-I para vectores reales ###################################################################

function dst1D_I!(input::Vector{Float64}, output::Vector{Float64}, buffers)
    copyto!(buffers.temp_in, input)
    mul!(buffers.temp_out, buffers.plan, buffers.temp_in)
    output .= buffers.temp_out
end

######################## DST-I para matrices ##########################################################################

function  dst2D_I!(u::Matrix{Float64}, result::Matrix{Float64})
    tid = Threads.threadid()
    buf = DST_BUFFERS[tid]

    for j in axes(u, 2)
        for i in 1:dim
            val = u[i, j]
            buf.real_buf[i] = val
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)

        for i in 1:dim
            result[i, j] = buf.real_view[i]
        end
    end

    for i in axes(result, 1)
        for j in 1:dim
            val = result[i, j]
            buf.real_buf[j] = val
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)

        for j in 1:dim
            result[i, j] = buf.real_view[j] / (2L)
        end
    end

    return nothing
end 

function  dst2D_I!(u::Matrix{ComplexF64}, result::Matrix{ComplexF64})
    tid = Threads.threadid()
    buf = DST_BUFFERS[tid]

    for j in axes(u, 2)
        for i in 1:dim
            val = u[i, j]
            buf.real_buf[i] = real(val)
            buf.imag_buf[i] = imag(val)
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        dst1D_I!(buf.imag_buf, buf.imag_view, buf)

        for i in 1:dim
            result[i, j] = ComplexF64(buf.real_view[i], buf.imag_view[i])
        end
    end

    for i in axes(result, 1)
        for j in 1:dim
            val = result[i, j]
            buf.real_buf[j] = real(val)
            buf.imag_buf[j] = imag(val)
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        dst1D_I!(buf.imag_buf, buf.imag_view, buf)

        for j in 1:dim
            result[i, j] = ComplexF64(buf.real_view[j], buf.imag_view[j]) / (2L)
        end
    end

    return nothing
end 

#= 
function  dst2D_I!(u::Matrix{T}, result::Matrix{T}) where {T <: Union{Float64, ComplexF64}}
    tid = Threads.threadid()
    buf = DST_BUFFERS[tid]

    for j in axes(u, 2)
        for i in 1:dim
            val = u[i, j]
            buf.real_buf[i] = T <: ComplexF64 ? real(val) : val
            if T <: ComplexF64
                buf.imag_buf[i] = imag(val)
            end
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        if T <: ComplexF64
            dst1D_I!(buf.imag_buf, buf.imag_view, buf)
        end

        for i in 1:dim
            result[i, j] = T <: ComplexF64 ? ComplexF64(buf.real_view[i], buf.imag_view[i]) : buf.real_view[i]
        end
    end

    for i in axes(result, 1)
        for j in 1:dim
            val = result[i, j]
            buf.real_buf[j] = T <: ComplexF64 ? real(val) : val
            if T <: ComplexF64
                buf.imag_buf[j] = imag(val)
            end
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        if T <: ComplexF64
            dst1D_I!(buf.imag_buf, buf.imag_view, buf)
        end

        for j in 1:dim
            result[i, j] = T <: ComplexF64 ? ComplexF64(buf.real_view[j], buf.imag_view[j]) / (2L) : buf.real_view[j] / (2L)
        end
    end

    return nothing
end 
 =#