# Тесты ядра gost_core.jl.  Запуск:  julia test_gost_core.jl   (только стандартная библиотека Julia)
using Test, Random, Statistics
include(joinpath(@__DIR__, "gost_core.jl"))
using .GostCore

disc(n = 128; r = 0.40, shade = 0.0) = [ (d = ((i/n-0.5)^2 + (j/n-0.5)^2); d < r^2 ? 100.0*(1 - shade*d/r^2) : 0.0) for i in 1:n, j in 1:n]
noisy(clean, σ, rng) = abs.(clean .+ σ .* (randn(rng, size(clean)...) .+ im .* randn(rng, size(clean)...)))

@testset "хи-статистика" begin
    @test isapprox(GostCore.chi_std_factor(1), 0.655, atol = 1e-3)
    @test isapprox(GostCore.chi_std_factor(4), 0.695, atol = 1e-3)
    @test isapprox(GostCore.chi_mean_over_std(1), 1.913, atol = 1e-3)
    @test isapprox(GostCore.chi_mean_over_std(4), 3.943, atol = 1e-3)
end

@testset "маски и U" begin
    A = disc()
    m = GostCore.object_mask(A); roi = GostCore.roi_fraction(m, 0.85)
    @test count(roi) / count(m) >= 0.85
    @test GostCore.nonuniformity_u(A, roi) < 1e-9
    @test GostCore.piu(A, roi) > 99.9
    d = GostCore.distance_to_object(m)
    small = falses(30, 40); small[10:14, 8:20] .= true; small[25, 35] = true
    dd = GostCore.distance_to_object(small); idx = findall(small)
    brute = [minimum(sqrt((i-I[1])^2 + (j-I[2])^2) for I in idx) for i in 1:30, j in 1:40]
    @test maximum(abs.(dd .- brute)) < 1e-9
    @test minimum(d[m]) == 0
end

@testset "ОСШ: по фону и по двум сканам" begin
    rng = MersenneTwister(1); c = disc(; shade = 0.0)
    r = [GostCore.analyze_robust(noisy(c, 5.0, rng), noisy(c, 5.0, rng)) for _ in 1:20]
    @test abs(mean(x.snr_diff for x in r) / 20 - 1) < 0.05
    @test abs(mean(x.snr_bg for x in r) / 20 - 1) < 0.10
    @test all(x.n_channels == 1 for x in r)
end

@testset "число каналов" begin
    rng = MersenneTwister(3); c = disc()
    rss(nc) = sqrt.(sum(abs2.(c ./ sqrt(nc) .+ 5.0 .* (randn(rng, size(c)...) .+ im .* randn(rng, size(c)...))) for _ in 1:nc))
    for nc in (1, 4)
        A = rss(nc); m = GostCore.object_mask(A)
        @test GostCore.estimate_n_channels(A, GostCore.background_mask_far(m; dist_frac = 0.15))[1] == nc
    end
end

@testset "дефекты и предупреждения" begin
    rng = MersenneTwister(5); c = disc(; shade = 0.2)
    clean = GostCore.analyze_robust(noisy(c, 1.0, rng))
    b = copy(c); n = 128
    for i in 1:n, j in 1:n
        (i/n-0.55)^2 + (j/n-0.5)^2 < 0.03^2 && (b[i, j] = 0.0)
    end
    bub = GostCore.analyze_robust(noisy(b, 1.0, rng))
    @test bub.defect_score > 3 * max(clean.defect_score, 10)
    @test any(occursin("defect_score", w) for w in bub.warnings)
    @test GostCore.gost_verdict(GostCore.gost_metrics(noisy(b, 1.0, rng)))[1] == "Не определён"
    z = GostCore.analyze_robust(disc())          # без шума: фон из нулей
    @test isnan(z.snr) && any(occursin("нулей", w) for w in z.warnings)
end

@testset "совместимость с блокнотами" begin
    m = GostCore.gost_metrics(noisy(disc(; shade = 0.1), 1.0, MersenneTwister(7)))
    @test m isa GostCore.MetricResult && isfinite(m.snr) && isfinite(m.piu) && m.roi_pixels > 0
    @test GostCore.finite_or_nothing(NaN) === nothing
    l = GostCore.gost_metrics_legacy(noisy(disc(), 1.0, MersenneTwister(7)))
    @test isfinite(l.snr)
end
