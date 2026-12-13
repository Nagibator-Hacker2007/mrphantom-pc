# gost_core.jl — ядро метрик МР-изображений по ГОСТ Р 59092-2020 (версия 0.3).
# Общий код для блокнотов Pluto; кладётся в ТУ ЖЕ папку, что и блокноты. Зависит только от Statistics.
#
# Соответствует Python-библиотеке mrphantom_qc 0.3 (файл mrphantom_qc/metrics.py) и статье:
#   * область интереса (ROI) занимает не менее 85 % площади объекта (эрозия маски объекта);
#   * U — неоднородность (п. 7.2.1.4), PIU — интегральная однородность (в ГОСТ не определена);
#   * ОСШ по двум сканам (п. 7.1.1.4) и по одному изображению (п. 7.1.3.4) с коэффициентом k для числа каналов;
#   * ОСШ по одному изображению считается по ДАЛЬНЕМУ фону (нет колец Гиббса), число каналов оценивается по фону;
#   * U_smooth3 (U после усреднения 3×3), defect_score (локальные дефекты) и список предупреждений.
# Прежняя функция gost_metrics (ROI = 25 % ближайших к центру пикселей) сохранена как gost_metrics_legacy.

module GostCore

using Statistics

const RAYLEIGH_K = 0.655     # СКО магнитудного шума = 0.655·σ гауссова шума (одноканальная катушка)
const SNR_MIN    = 20.0      # условный порог
const PIU_MIN    = 85.0      # условный порог, %
const DEFECT_MAX = 30.0      # defect_score выше порога: в ROI локальные структуры

finite_or_nothing(x) = (x isa Real && isfinite(x)) ? x : nothing    # используется блокнотами при записи JSON

# ---------------------------------------------------------------- статистика хи-распределения (n каналов)

# Γ(n+1/2)/Γ(n) для целого n по рекуррентной формуле (без SpecialFunctions)
function _gamma_ratio(n::Integer)
    r = sqrt(pi) / 2
    for j in 1:n-1
        r *= (j + 0.5) / j
    end
    return r
end

"Среднее фона / σ для корня из суммы квадратов n каналов (хи, 2n степеней свободы)."
chi_mean_factor(n::Integer) = sqrt(2.0) * _gamma_ratio(n)

"СКО фона / σ: 0.655 при n = 1, 0.695 при n = 4."
chi_std_factor(n::Integer) = sqrt(2n - chi_mean_factor(n)^2)

"Среднее / СКО фона: 1.913 при n = 1, 3.943 при n = 4."
chi_mean_over_std(n::Integer) = chi_mean_factor(n) / chi_std_factor(n)

# ---------------------------------------------------------------- морфология (крест, как в scipy по умолчанию)

function _dilate(m::AbstractMatrix{Bool})
    h, w = size(m)
    out = BitMatrix(m)
    @inbounds for j in 1:w, i in 1:h
        if m[i, j]
            i > 1 && (out[i-1, j] = true)
            i < h && (out[i+1, j] = true)
            j > 1 && (out[i, j-1] = true)
            j < w && (out[i, j+1] = true)
        end
    end
    return out
end

# за границей изображения считаем «пусто», как scipy.ndimage.binary_erosion по умолчанию
function _erode(m::AbstractMatrix{Bool})
    h, w = size(m)
    out = falses(h, w)
    @inbounds for j in 2:w-1, i in 2:h-1
        if m[i, j] && m[i-1, j] && m[i+1, j] && m[i, j-1] && m[i, j+1]
            out[i, j] = true
        end
    end
    return out
end

function _repeat(f, m, n::Integer)
    for _ in 1:n
        m = f(m)
    end
    return m
end

function _largest_component(m::AbstractMatrix{Bool})
    h, w = size(m)
    lab = zeros(Int32, h, w)
    best, bestsize, nl = 0, 0, 0
    stack = Tuple{Int,Int}[]
    for j in 1:w, i in 1:h
        (m[i, j] && lab[i, j] == 0) || continue
        nl += 1
        lab[i, j] = nl
        push!(stack, (i, j))
        sz = 0
        while !isempty(stack)
            a, b = pop!(stack)
            sz += 1
            for (da, db) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                x, y = a + da, b + db
                if 1 <= x <= h && 1 <= y <= w && m[x, y] && lab[x, y] == 0
                    lab[x, y] = nl
                    push!(stack, (x, y))
                end
            end
        end
        if sz > bestsize
            bestsize, best = sz, nl
        end
    end
    return best == 0 ? falses(h, w) : BitMatrix(lab .== best)
end

# заполнение отверстий: фон, достижимый с границы, остаётся фоном
function _fill_holes(m::AbstractMatrix{Bool})
    h, w = size(m)
    reached = falses(h, w)
    stack = Tuple{Int,Int}[]
    function seed(i, j)
        if !m[i, j] && !reached[i, j]
            reached[i, j] = true
            push!(stack, (i, j))
        end
    end
    for i in 1:h; seed(i, 1); seed(i, w); end
    for j in 1:w; seed(1, j); seed(h, j); end
    while !isempty(stack)
        a, b = pop!(stack)
        for (da, db) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            x, y = a + da, b + db
            if 1 <= x <= h && 1 <= y <= w && !m[x, y] && !reached[x, y]
                reached[x, y] = true
                push!(stack, (x, y))
            end
        end
    end
    return BitMatrix(.!reached)
end

# ---------------------------------------------------------------- расстояние до объекта (Felzenszwalb)

function _edt1d(f::Vector{Float64})
    n = length(f)
    d = zeros(n); v = zeros(Int, n); z = zeros(n + 1)
    k = 1
    v[1] = 1; z[1] = -Inf; z[2] = Inf
    for q in 2:n
        s = ((f[q] + float(q)^2) - (f[v[k]] + float(v[k])^2)) / (2q - 2v[k])
        while s <= z[k]
            k -= 1
            s = ((f[q] + float(q)^2) - (f[v[k]] + float(v[k])^2)) / (2q - 2v[k])
        end
        k += 1
        v[k] = q; z[k] = s; z[k+1] = Inf
    end
    k = 1
    for q in 1:n
        while z[k+1] < q
            k += 1
        end
        d[q] = float(q - v[k])^2 + f[v[k]]
    end
    return d
end

"Евклидово расстояние от каждого пикселя до ближайшего пикселя объекта (в объекте 0)."
function distance_to_object(mask::AbstractMatrix{Bool})
    h, w = size(mask)
    G = [mask[i, j] ? 0.0 : 1e20 for i in 1:h, j in 1:w]
    for j in 1:w
        G[:, j] = _edt1d(G[:, j])
    end
    for i in 1:h
        G[i, :] = _edt1d(G[i, :])
    end
    return sqrt.(G)
end

# ---------------------------------------------------------------- фильтры (reflect, как в scipy)

_refl(i::Int, n::Int) = i < 1 ? 1 - i : (i > n ? 2n + 1 - i : i)

"Среднее по окну sz×sz (граница отражается)."
function uniform_filter(A::AbstractMatrix{<:Real}, sz::Int)
    h, w = size(A)
    r = sz ÷ 2
    tmp = zeros(Float64, h, w)
    out = zeros(Float64, h, w)
    for j in 1:w, i in 1:h
        acc = 0.0
        for t in -r:r
            acc += A[_refl(i + t, h), j]
        end
        tmp[i, j] = acc / sz
    end
    for j in 1:w, i in 1:h
        acc = 0.0
        for t in -r:r
            acc += tmp[i, _refl(j + t, w)]
        end
        out[i, j] = acc / sz
    end
    return out
end

# медиана по окну sz×sz только в выбранных пикселях
function _median_at(A::AbstractMatrix{Float64}, sel::AbstractMatrix{Bool}, sz::Int)
    h, w = size(A)
    r = sz ÷ 2
    buf = Vector{Float64}(undef, sz * sz)
    out = fill(NaN, h, w)
    for I in findall(sel)
        i, j = I[1], I[2]
        n = 0
        for b in -r:r, a in -r:r
            n += 1
            buf[n] = A[_refl(i + a, h), _refl(j + b, w)]
        end
        out[i, j] = median!(buf)
    end
    return out
end

# ---------------------------------------------------------------- маски

"Порог Оцу (центр столбца гистограммы, как в mrphantom_qc.otsu)."
function otsu_threshold(A::AbstractMatrix{<:Real}; bins::Int = 256)
    lo, hi = extrema(A)
    hi == lo && return Float64(lo)
    h = zeros(Int, bins)
    sc = bins / (hi - lo)
    for x in A
        h[clamp(floor(Int, (x - lo) * sc) + 1, 1, bins)] += 1
    end
    c = [lo + (i - 0.5) * (hi - lo) / bins for i in 1:bins]
    w0 = cumsum(h); w1 = w0[end] .- w0
    cs = cumsum(h .* c)
    m0 = cs ./ max.(w0, 1)
    m1 = (cs[end] .- cs) ./ max.(w1, 1)
    return c[argmax(Float64.(w0) .* Float64.(w1) .* (m0 .- m1) .^ 2)]
end

"Маска объекта: Оцу, раскрытие, наибольшая связная область, заполнение отверстий."
function object_mask(A::AbstractMatrix{<:Real})
    m = BitMatrix(A .> otsu_threshold(A))
    m = _dilate(_erode(m))
    return _fill_holes(_largest_component(m))
end

"ROI: наименьшая эрозия, при которой ROI ещё занимает не менее `fraction` площади объекта (ГОСТ: 85 %)."
function roi_fraction(mask::AbstractMatrix{Bool}, fraction::Real = 0.85)
    a0 = count(mask)
    roi = BitMatrix(mask)
    for _ in 1:200
        nxt = _erode(roi)
        count(nxt) < fraction * a0 && break
        roi = nxt
    end
    return roi
end

function _clear_edges!(bg::BitMatrix, edge::Int)
    bg[1:edge, :] .= false; bg[end-edge+1:end, :] .= false
    bg[:, 1:edge] .= false; bg[:, end-edge+1:end] .= false
    return bg
end

"Фон рядом с объектом: вне маски, расширенной на `margin` пикселей, без краевой полосы."
function background_mask(mask::AbstractMatrix{Bool}; margin::Int = 3, edge::Int = 2)
    return _clear_edges!(BitMatrix(.!_repeat(_dilate, BitMatrix(mask), margin)), edge)
end

"Дальний фон: пиксели не ближе dist_frac·min(размер изображения) к объекту (меньше колец Гиббса)."
function background_mask_far(mask::AbstractMatrix{Bool}; dist_frac::Real = 0.10, edge::Int = 2)
    d = distance_to_object(mask)
    return _clear_edges!(BitMatrix(d .>= dist_frac * min(size(mask)...)), edge)
end

# ---------------------------------------------------------------- метрики

function piu(img::AbstractMatrix{<:Real}, roi::AbstractMatrix{Bool})
    s = img[roi]
    lo, hi = quantile(s, 0.01), quantile(s, 0.99)
    return 100.0 * (1.0 - (hi - lo) / (hi + lo))
end

"Неоднородность U, %: среднее абсолютное отклонение в ROI / среднее значение (п. 7.2.1.4)."
function nonuniformity_u(img::AbstractMatrix{<:Real}, roi::AbstractMatrix{Bool})
    s = img[roi]
    μ = mean(s)
    return 100.0 * mean(abs.(s .- μ)) / μ
end

"U после усреднения sz×sz: убирает вклад шума одиночного скана."
u_smoothed(img::AbstractMatrix{<:Real}, roi::AbstractMatrix{Bool}; sz::Int = 3) =
    nonuniformity_u(uniform_filter(img, sz), roi)

"ОСШ по фону (п. 7.1.3.4): среднее ROI / (СКО фона / k)."
function snr_background(img::AbstractMatrix{<:Real}, roi::AbstractMatrix{Bool}, bg::AbstractMatrix{Bool}, k::Real = RAYLEIGH_K)
    sd = std(img[bg])
    return sd == 0 ? Inf : mean(img[roi]) / (sd / k)
end

"ОСШ по двум сканам (п. 7.1.1.4): среднее / (СКО разности / √2) в ROI."
function snr_difference(img1::AbstractMatrix{<:Real}, img2::AbstractMatrix{<:Real}, roi::AbstractMatrix{Bool})
    d = (img1 .- img2)[roi]
    return 0.5 * (mean(img1[roi]) + mean(img2[roi])) / (std(d) / sqrt(2.0))
end

"""
    estimate_n_channels(img, bg; n_max=32) -> (n, ok)

Эффективное число каналов по статистике фона (среднее/СКО хи-распределения). ok = false, если фон не похож на чистый шум
(после фильтрации, остаточный сигнал, обрезанные данные).
"""
function estimate_n_channels(img::AbstractMatrix{<:Real}, bg::AbstractMatrix{Bool}; n_max::Int = 32)
    v = img[bg]
    r = mean(v) / std(v)
    ratios = [chi_mean_over_std(n) for n in 1:n_max]
    n = argmin(abs.(ratios .- r))
    ok = (ratios[1] * 0.93 <= r <= ratios[end] * 1.05) && n < n_max
    return n, ok
end

"""
    defect_score(img, roi; sz=5, bg_sz=25)

Наибольшее локальное отклонение, %: сглаженное изображение против собственной крупномасштабной медианы внутри ROI
(суженной на половину окна). Плавное затенение даёт малые значения (около 8–10), пузыри и вставки – десятки и сотни.
"""
function defect_score(img::AbstractMatrix{<:Real}, roi::AbstractMatrix{Bool}; sz::Int = 5, bg_sz::Int = 25)
    sm = uniform_filter(img, sz)
    inner = _repeat(_erode, BitMatrix(roi), bg_sz ÷ 2)
    sel = any(inner) ? inner : BitMatrix(roi)
    ref = _median_at(sm, sel, bg_sz)
    return maximum(100.0 .* abs.(sm[sel] .- ref[sel]) ./ max.(ref[sel], 1e-12))
end

# ---------------------------------------------------------------- полный анализ

Base.@kwdef struct RobustResult
    object_px::Int = 0
    roi_px::Int = 0
    roi_share::Float64 = NaN
    piu::Float64 = NaN
    u::Float64 = NaN
    u_smooth3::Float64 = NaN
    defect_score::Float64 = NaN
    n_channels::Int = 1
    snr_bg::Float64 = NaN
    snr_diff::Float64 = NaN
    snr::Float64 = NaN
    snr_method::String = ""
    bg_px::Int = 0
    bg_zero_share::Float64 = NaN
    signal_mean::Float64 = NaN
    warnings::Vector{String} = String[]
end

_clean(img) = map(x -> isfinite(x) ? Float64(x) : 0.0, img)

"""
    analyze_robust(img1, img2=nothing; roi_share=0.85, dist_frac=0.15, k=nothing) -> RobustResult

ОСШ: по двум сканам, если задан img2, иначе по дальнему фону с коэффициентом k для оцененного числа каналов
(или заданным k). U выдаётся без сглаживания и после усреднения 3×3. Список `warnings` предупреждает о неприменимых данных.
"""
function analyze_robust(img1::AbstractMatrix{<:Real}, img2::Union{Nothing,AbstractMatrix{<:Real}} = nothing;
                        roi_share::Real = 0.85, dist_frac::Real = 0.15, k::Union{Nothing,Real} = nothing)
    A = _clean(img1)
    warn = String[]
    if min(size(A)...) < 16 || maximum(A) <= 0
        return RobustResult(warnings = ["изображение слишком мало или пустое"])
    end
    m = object_mask(A)
    if count(m) < 50
        return RobustResult(object_px = count(m), warnings = ["объект не выделен"])
    end
    roi = roi_fraction(m, roi_share)
    bg_far = background_mask_far(m; dist_frac = dist_frac)
    if count(bg_far) < 500
        bg_far = background_mask_far(m; dist_frac = 0.10)
    end
    bg = count(bg_far) >= 500 ? bg_far : background_mask(m)
    if count(bg) < 10
        return RobustResult(object_px = count(m), roi_px = count(roi), warnings = ["нет фоновой области для оценки шума"])
    end
    n_ch, ok = estimate_n_channels(A, bg)
    kk = k === nothing ? chi_std_factor(ok ? n_ch : 1) : Float64(k)
    snr_bg = snr_background(A, roi, bg, kk)
    zero_share = mean(A[bg] .== 0)
    obj_share = count(roi) / count(m)
    dscore = defect_score(A, roi)
    snr, method, snr_d = snr_bg, "фон", NaN
    if img2 !== nothing
        snr_d = snr_difference(A, _clean(img2), roi)
        snr, method = snr_d, "разность"
    elseif isfinite(snr_bg) && snr_bg > 20
        push!(warn, "ОСШ по фону занижено при высоком ОСШ (артефакты Гиббса); лучше два скана")
    end
    if zero_share > 0.05      # данные обрезаны или отфильтрованы: в фоне нет шума
        snr_bg = NaN
        if img2 === nothing
            snr, method = NaN, "не определено"
        end
        push!(warn, "фон содержит $(round(Int, 100 * zero_share)) % точных нулей (данные обработаны): ОСШ не определено, нужны два скана")
    end
    count(bg_far) < 500 && push!(warn, "дальний фон меньше 500 пикселей, использован ближний")
    ok || push!(warn, "фон не соответствует хи-распределению: ОСШ по фону ненадёжно")
    obj_share < roi_share - 0.02 && push!(warn, "доля ROI меньше $(round(Int, 100 * roi_share)) %")
    count(m) > 0.6 * length(m) && push!(warn, "объект занимает большую часть изображения: маска и фон могут быть неверными")
    dscore > 30 && push!(warn, "defect_score > 30: в ROI есть локальные структуры (пузыри, вставки, включения); U и PIU описывают их, а не однородность жидкости")
    isfinite(snr) && snr < 50 && push!(warn, "ОСШ < 50: U одиночного скана завышена шумом, смотрите U_smooth3 или усреднённые сканы")
    return RobustResult(object_px = count(m), roi_px = count(roi), roi_share = obj_share,
                        piu = piu(A, roi), u = nonuniformity_u(A, roi), u_smooth3 = u_smoothed(A, roi),
                        defect_score = dscore, n_channels = n_ch, snr_bg = snr_bg, snr_diff = snr_d,
                        snr = snr, snr_method = method, bg_px = count(bg), bg_zero_share = zero_share,
                        signal_mean = mean(A[roi]), warnings = warn)
end

# ---------------------------------------------------------------- интерфейс для блокнотов Pluto

Base.@kwdef struct MetricResult
    snr::Float64 = NaN
    piu::Float64 = NaN
    signal_mean::Float64 = NaN     # в исходных единицах изображения
    noise_sigma::Float64 = NaN     # оценка σ гауссова шума, исходные единицы
    roi_pixels::Int = 0
    bg_pixels::Int = 0
    obj_fraction::Float64 = NaN    # доля объекта в кадре
    note::String = ""
    # добавлено в версии 0.3
    u::Float64 = NaN
    u_smooth3::Float64 = NaN
    defect_score::Float64 = NaN
    n_channels::Int = 1
    roi_share::Float64 = NaN       # доля ROI от площади объекта
    warnings::Vector{String} = String[]
end

"""
    gost_metrics(img; roi_area_fraction=0.85, rayleigh_k=nothing)

Для блокнотов: ОСШ (по дальнему фону, k оценивается по числу каналов или задаётся `rayleigh_k`), PIU и U в ROI,
занимающей `roi_area_fraction` (по умолчанию 0.85 по ГОСТ) площади объекта. `img` — двумерное МАГНИТУДНОЕ изображение.
Прежний вариант (ROI = 25 % пикселей у центра) доступен как `gost_metrics_legacy`.
"""
function gost_metrics(img::AbstractMatrix{<:Real}; roi_area_fraction::Real = 0.85, rayleigh_k::Union{Nothing,Real} = nothing)
    r = analyze_robust(img; roi_share = roi_area_fraction, k = rayleigh_k)
    h, w = size(img)
    frac = r.object_px / (h * w)
    snr = r.snr
    σn = isfinite(snr) && snr > 0 ? r.signal_mean / snr : NaN
    return MetricResult(snr = snr, piu = r.piu, signal_mean = r.signal_mean, noise_sigma = σn,
                        roi_pixels = r.roi_px, bg_pixels = r.bg_px, obj_fraction = frac,
                        note = join(r.warnings, "; "), u = r.u, u_smooth3 = r.u_smooth3,
                        defect_score = r.defect_score, n_channels = r.n_channels, roi_share = r.roi_share,
                        warnings = r.warnings)
end

function gost_verdict(m::MetricResult)
    fail = String[]
    undef = String[]
    if isnan(m.piu)
        push!(undef, isempty(m.note) ? "метрики не определены" : m.note)
    elseif m.piu < PIU_MIN
        push!(fail, "Неоднородность (PIU < 85 %)")
    end
    if !isfinite(m.snr) && !isnan(m.piu)
        push!(undef, "SNR не определён: " * (isempty(m.note) ? "нет шума/фона" : m.note))
    elseif isfinite(m.snr) && m.snr < SNR_MIN
        push!(fail, "Низкий SNR (< 20)")
    end
    if !isnan(m.defect_score) && m.defect_score > DEFECT_MAX
        push!(undef, "в ROI локальные структуры (defect_score = $(round(m.defect_score, digits = 0))): U и PIU не характеризуют однородность")
    end
    !isempty(fail)  && return ("Не пройден", join(fail, ", "))
    !isempty(undef) && return ("Не определён", join(undef, "; "))
    return ("Пройден", "В допуске")
end

# ---------------------------------------------------------------- прежний алгоритм (для воспроизведения старых результатов)

function otsu_level(v::AbstractVector{<:Real}; bins::Int = 256)
    lo, hi = extrema(v)
    hi == lo && return lo
    counts = zeros(Int, bins)
    for x in v
        i = clamp(floor(Int, (x - lo) / (hi - lo) * bins) + 1, 1, bins)
        counts[i] += 1
    end
    p = counts ./ sum(counts)
    centers = [lo + (i - 0.5) * (hi - lo) / bins for i in 1:bins]
    w0 = cumsum(p)
    m  = cumsum(p .* centers)
    mt = m[end]
    best, bi = -1.0, 1
    for i in 1:bins-1
        d = w0[i] * (1 - w0[i])
        d < 1e-12 && continue
        sb = (mt * w0[i] - m[i])^2 / d
        if sb > best
            best, bi = sb, i
        end
    end
    return lo + bi * (hi - lo) / bins
end

function box_dilate(m::AbstractMatrix{Bool}, r::Int)
    h, w = size(m)
    out = falses(h, w)
    for j in 1:w, i in 1:h
        m[i, j] || continue
        out[max(1, i - r):min(h, i + r), max(1, j - r):min(w, j + r)] .= true
    end
    return out
end
box_erode(m::AbstractMatrix{Bool}, r::Int) = .!box_dilate(.!m, r)

"""
    gost_metrics_legacy(img; roi_area_fraction=0.25)

Прежний алгоритм: SNR = mean(ROI) / (std(фон) / 0.655), ROI = 25 % пикселей объекта, ближайших к центру;
PIU = 100·(1 − (S99 − S1)/(S99 + S1)). Не соответствует требованию ГОСТ о ROI не менее 85 %.
"""
function gost_metrics_legacy(img::AbstractMatrix{<:Real}; roi_area_fraction::Float64 = 0.25, rayleigh_k::Float64 = RAYLEIGH_K)
    A = replace(x -> isfinite(x) ? x : 0.0, Float64.(img))
    h, w = size(A)
    mx = maximum(A)
    if min(h, w) < 16 || mx <= 0
        return MetricResult(note = "изображение слишком мало или пустое")
    end
    A ./= mx

    mask = A .> otsu_level(vec(A))
    frac = mean(mask)
    if frac < 0.02
        return MetricResult(obj_fraction = frac, note = "объект не выделен (доля < 2 %)")
    end

    r = max(2, round(Int, 0.02 * min(h, w)))
    core = box_erode(mask, r)
    ncore = count(core)
    if ncore < 50
        return MetricResult(obj_fraction = frac, note = "область объекта слишком мала для ROI")
    end
    idx = findall(core)
    cy = median([I[1] for I in idx])
    cx = median([I[2] for I in idx])
    nsel = max(1, round(Int, roi_area_fraction * ncore))
    d2 = [(I[1] - cy)^2 + (I[2] - cx)^2 for I in idx]
    sel = idx[sortperm(d2)[1:min(nsel, length(idx))]]
    roi = falses(h, w)
    for I in sel
        roi[I] = true
    end
    nroi = count(roi)
    if nroi < 25
        return MetricResult(obj_fraction = frac, note = "ROI слишком мала")
    end

    S = A[roi]
    μ = mean(S)
    hi, lo = quantile(S, 0.99), quantile(S, 0.01)
    piu_ = 100.0 * (1.0 - (hi - lo) / (hi + lo + 1e-12))

    bg = box_erode(.!box_dilate(mask, r), r)
    nbg = count(bg)
    notes = String[]
    snr, σn = NaN, NaN
    if nbg < 100
        push!(notes, "нет фоновой области для оценки шума")
    else
        sd = std(A[bg])
        σn = sd / rayleigh_k
        if sd < 1e-6
            snr = Inf
            push!(notes, "фон без шума: SNR не ограничен")
        else
            snr = μ / σn
        end
    end
    return MetricResult(snr = snr, piu = piu_, signal_mean = μ * mx, noise_sigma = σn * mx,
                        roi_pixels = nroi, bg_pixels = nbg, obj_fraction = frac,
                        note = join(notes, "; "))
end

end # module GostCore
