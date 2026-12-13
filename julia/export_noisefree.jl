# Экспорт бесшумных комплексных изображений KomaMRI (однородный и «мозговой» фантомы).
# Запуск:  julia export_noisefree.jl   (из папки "конференция", где лежит этот файл)
# Результат: Z0_uniform_re.csv / _im.csv, Z0_brain_re.csv / _im.csv, export_info.txt
using KomaMRI, DelimitedFiles

function recon_complex(raw)
    P  = raw.profiles
    nl = length(P)
    ns = size(P[1].data, 1)
    K  = ComplexF64[P[i].data[j, 1] for i in 1:nl, j in 1:ns]
    W(n) = [exp(2π * im * (a * b) / n) / n for a in 0:n-1, b in 0:n-1]
    function ift2(Kin)
        Kc = circshift(Kin, (-(nl ÷ 2), -(ns ÷ 2)))
        Z  = W(nl) * Kc * transpose(W(ns))
        return circshift(Z, (nl ÷ 2, ns ÷ 2))
    end
    flip_odd  = copy(K); flip_odd[2:2:end, :]  = flip_odd[2:2:end, end:-1:1]
    flip_even = copy(K); flip_even[1:2:end, :] = flip_even[1:2:end, end:-1:1]
    cands = [ift2(K), ift2(flip_odd), ift2(flip_even)]
    sharp(Z) = (A = abs.(Z); maximum(A) / (sum(A) + eps()))
    return cands[argmax(sharp.(cands))]
end

function uniform_phantom(; n::Int = 50, half::Float64 = 0.05)
    xs = repeat(range(-half, half; length = n), inner = n)
    ys = repeat(range(-half, half; length = n), outer = n)
    return Phantom(name = "Uniform Square GOST", x = xs, y = ys,
                   T1 = fill(1000e-3, length(xs)), T2 = fill(100e-3, length(xs)),
                   ρ = fill(1.0, length(xs)))
end

sys = Scanner()
B1  = sys.B1
Trf = (π/2) / (2π * 42.577478e6 * B1)
seq = PulseDesigner.RF_hard(B1, Trf, sys) + PulseDesigner.EPI(0.23, 64, sys)

info = IOBuffer()
println(info, "KomaMRI export, Julia ", VERSION, ", B0 = ", sys.B0, " T, EPI 64x64, FOV 0.23 m")
for (tag, ph) in (("uniform", uniform_phantom()), ("brain", brain_phantom2D()))
    raw = simulate(ph, seq, sys)
    Z0  = recon_complex(raw)
    writedlm("Z0_$(tag)_re.csv", real.(Z0), ',')
    writedlm("Z0_$(tag)_im.csv", imag.(Z0), ',')
    println(info, tag, ": size ", size(Z0), ", max|Z| = ", maximum(abs.(Z0)))
    println(tag, " готово: ", size(Z0))
end
write("export_info.txt", String(take!(info)))
println("Готово: файлы Z0_*.csv и export_info.txt в текущей папке")
