using Plots
using FFTW
using LaTeXStrings
using Random

const filepath = "C:/sdc_labs/lab2/Sa66.txt"

Δt  = parse(Float64, split(readline(filepath), ':')[2])  # шаг дискретизации
originalsignal = parse.(Float64, readlines(filepath)[2:end])  # сами сигналы

@assert length(originalsignal) == 512

println("Шаг дискретизации Δt = $Δt, длительность сигнала: $(length(originalsignal))\n\n")
originalsignalplot = plot(Δt .* (0:length(originalsignal) - 1), originalsignal, 
                            minorgrid=true, 
                            label="Исходный сигнал в дискретной форме", 
                            xlabel=L"t, \mathrm{с} ",
                            ylabel=L"x(t)", 
                            legend=:outertop
                        )
display(originalsignalplot)
savefig(originalsignalplot, joinpath(@__DIR__, "Картинка №0_Исходный сигнал в дискретной форме.png"))


# ДПФ

spectrum = fft(originalsignal)
spectrummodulus = abs.(spectrum)

spectrumplot = plot(0:length(spectrummodulus) - 1, spectrummodulus, 
                            minorgrid=true, 
                            label="Спектр", 
                            xlabel=L"k",
                            ylabel=L"|X_k|", 
                            legend=:outertop
                        )
display(spectrumplot)
savefig(spectrumplot, joinpath(@__DIR__, "Картинка №1_Массив модулей спектра.png"))

spectrum_modulus_first_maximum_index = argmax(spectrummodulus[1:length(spectrummodulus) ÷ 2])
eps_for_deleted_neighbourhood = 3
spectrum_modulus_without_first_maximum_index = copy(spectrummodulus)

leftborderindex = max(1, spectrum_modulus_first_maximum_index - eps_for_deleted_neighbourhood)
rightborderindex = min(spectrum_modulus_first_maximum_index + eps_for_deleted_neighbourhood, length(spectrummodulus))
spectrum_modulus_without_first_maximum_index[leftborderindex:rightborderindex] .= 0
spectrum_modulus_second_maximum_index = 
    argmax(spectrum_modulus_without_first_maximum_index[1:length(spectrummodulus) ÷ 2])

window_duration = length(originalsignal)Δt
f_s = 1 / Δt
f(k) = k / (window_duration)
ω(k) = 2π * f(k)

halfedoriginalsignal = copy(originalsignal[1:length(originalsignal) ÷ 2])
fgrid = (0:length(halfedoriginalsignal) - 1) ./ (length(originalsignal)Δt)
annotatedspectrummodulus = plot(fgrid,
                                spectrummodulus[1:length(halfedoriginalsignal)], 
                                minorgrid=true, 
                                label="Спектр", 
                                xlabel=L"f, \mathrm{Гц}", 
                                ylabel=L"|X_k|", 
                                ylims=(0, 1.3 * maximum(spectrummodulus[1:length(halfedoriginalsignal)])), 
                                legend=:topright,
                                title="Гармонических компонент: 2"
                            )


println("f_s = $f_s Гц, граница Найквиста f_s / 2 = $(f_s / 2) Гц\n")
for spectrum_modulus_maximum_index in (
    spectrum_modulus_first_maximum_index, 
    spectrum_modulus_second_maximum_index
    )
    println("""Пик при k = $(spectrum_modulus_maximum_index - 1):\t
              \tчастота пика f($(spectrum_modulus_maximum_index  - 1)) = $(f(spectrum_modulus_maximum_index - 1)) Гц\
              \n\tкруговые частоты ω($(spectrum_modulus_maximum_index - 1)) = $(ω(spectrum_modulus_maximum_index - 1)) рад/с
              \t|X| = $(spectrummodulus[spectrum_modulus_maximum_index])\n""")

    vline!(annotatedspectrummodulus, 
            [f(spectrum_modulus_maximum_index - 1)], 
            linestyle=:dash, label=""
        )
    annotate!(annotatedspectrummodulus, 
                f(spectrum_modulus_maximum_index - 1) - 0.175, 
                spectrummodulus[spectrum_modulus_maximum_index] + 10, 
                text(
                  "f = $(round(f(spectrum_modulus_maximum_index - 1), digits=2)) Гц\nω = $(round(ω(spectrum_modulus_maximum_index - 1), digits=2)) рад/с", 
                   :center,
                   7
                ))
end
savefig(annotatedspectrummodulus, joinpath(@__DIR__, "Картинка №2_Уменьшенное окно с указанием частот пиков гармоник.png"))
display(annotatedspectrummodulus)


Random.seed!(67)
noise = randn(length(halfedoriginalsignal))
σs = [2.0, 5.0, 8.0, 8.25, 8.5, 10.0]

# добавляем шум к исходному сигналу с помощью заранее заданные σs 
# и сохраняем графики в массив для красивого вывода лейаутом
noisyplots = []
for σ in σs
    noisysignal = halfedoriginalsignal .+ σ .* noise
    noisyspectrum = abs.(fft(noisysignal))
    noisyspectrumplot = plot(fgrid, noisyspectrum, minorgrid=true,
                                label="Спектр", legend=:top, title="σ = $σ",
                                ylims=(0, 2 * maximum(spectrummodulus[1:length(halfedoriginalsignal)])),
                                xlabel=L"f, Гц", ylabel=L"|Y_k|", 
                            )
    push!(noisyplots, noisyspectrumplot)
end

plot(noisyplots..., layout=(2, 3), size=(1000, 600))
savefig(joinpath(@__DIR__, "Картинка №3_Спектры с добавлением шумов.png"))

# увидели, что на переходе с 8.25 на 8.5 слабая гармоника теряется на графике
# теперь ищем более приближённо, при каком σ слабый сигнал становится неотличим от шума
for σ in 8.25:0.01:8.5
    # то же, что и раньше, только сжато:
    # берём половину исходного сигнала, добавляем шум, применяем ДПФ, 
    # находим модуль полученной характеристики сигнала
    noisymodulus = abs.(fft(halfedoriginalsignal .+ σ .* noise))
    noisymodulus[max(1, spectrum_modulus_first_maximum_index - eps_for_deleted_neighbourhood):min(length(noisymodulus), spectrum_modulus_first_maximum_index + eps_for_deleted_neighbourhood)] .= 0
    foundindex = argmax(noisymodulus)
    println("σ = $σ: найденный индекс = $foundindex (без шума $spectrum_modulus_second_maximum_index), ",
            "частота определена: $(abs(foundindex - spectrum_modulus_second_maximum_index) <= 1), ",
            "E_noise/E_x = $(round(sum(abs2, σ .* noise) / sum(abs2, halfedoriginalsignal), digits=2))")
end


for (σ, picturename) in ((8.39, "Картинка №4а_Шум на пороге, частота определяется"),
                          (8.4, "Картинка №4б_Шум выше порога, частота не определяется"))
    noisymodulus = abs.(fft(halfedoriginalsignal .+ σ .* noise))
    noisyplot = plot(fgrid, noisymodulus, minorgrid=true,
                      label="Спектр", legend=:topright,
                      xlabel=L"f, \mathrm{Гц}", ylabel=L"|Y_k|",
                      title="σ = $σ, E_noise/E_x = $(round(sum(abs2, σ .* noise) / sum(abs2, halfedoriginalsignal), digits=2))",
                      ylims=(0, 1.3 * maximum(noisymodulus)))
    vline!(noisyplot, [f(spectrum_modulus_second_maximum_index - 1)],
           linestyle=:dash, label="f слабой гармоники = $(round(f(spectrum_modulus_second_maximum_index - 1), digits=2)) Гц")
    display(noisyplot)
    savefig(noisyplot, joinpath(@__DIR__, picturename * ".png"))
end

energyplot = bar(["Сигнал", "Помеха (σ = 8.4)"],
                  [sum(abs2, halfedoriginalsignal), sum(abs2, 8.4 .* noise)],
                  legend=false,
                  ylabel=L"E",
                  title=title="E помехи ≈ 19 · E сигнала")
display(energyplot)
savefig(energyplot, joinpath(@__DIR__, "Картинка №5_Энергии сигнала и помехи.png"))



added_signal(Ω1, Ω2, A) = A .* cos.(Ω1 .* Δt .* (0:length(originalsignal) - 1)) .+
                          2A .* cos.(Ω2 .* Δt .* (0:length(originalsignal) - 1))

function spectrum_with_added_plot(Ω1, Ω2, A)
    modulus = abs.(fft(originalsignal .+ added_signal(Ω1, Ω2, A)))[1:length(halfedoriginalsignal)]
    return plot(fgrid, modulus,
                minorgrid=true,
                label="Спектр",
                xlabel=L"f, \mathrm{Гц}",
                ylabel=L"|X_k|",
                legend=:top,
                title="Исходный сигнал + добавка A·cos(Ω₁t) + 2A·cos(Ω₂t), A = $A\nΩ₁ = $(round(Ω1, digits=2)), Ω₂ = $(round(Ω2, digits=2)) рад/с")
end

nyquist_edge_plot = spectrum_with_added_plot(ω(130), ω(254), 1.5)
vline!(nyquist_edge_plot, [f(59), f(220)], linestyle=:dash, color=:gray, label="исходные гармоники")
vline!(nyquist_edge_plot, [f(130), f(254)], linestyle=:dash, color=:red, label="добавленные гармоники")
display(nyquist_edge_plot)
savefig(nyquist_edge_plot, joinpath(@__DIR__, "Картинка №4_Омега2 у границы Найквиста.png"))



# σs_weak_peak = [0.2, 0.25, 0.3, 0.35, 0.4, 0.5]
# plot([noisy_spectrum_plot(σ) for σ in σs_weak_peak]..., layout=(2, 3), size=(1000, 600))

# σ_visible, σ_hidden = 0.18, 0.4
# plot(noisy_spectrum_plot(σ_visible), title="σ = $σ_visible", size=(700, 450))
# savefig(joinpath(@__DIR__, "Картинка №2.png"))
# plot(noisy_spectrum_plot(σ_hidden), title="σ = $σ_hidden", size=(700, 450))
# savefig(joinpath(@__DIR__, "Картинка №3.png"))


# t = Δt .* (0:length(x)-1)
# Ω_nyquist = π / Δt
# println("Граница Найквиста Ω_N  = $Ω_nyquist рад/с, это $(Ω_nyquist / 2π) Гц")

# A_added = 0.4
# Ω1, Ω2 = 45.0, 65.0
# added_signal = A_added .* cos.(Ω1 .* t) .+ (2 * A_added) .* cos.(Ω2 .* t)

# combined_spectrum = abs.(fft(x .+ added_signal))[1:length(x) ÷ 2]
# plot(fgrid, combined_spectrum, 
#       minorgrid=true, legend=false, 
#       xlabel=L"f, Гц", ylabel=L"|Z_k|"
#     )
# savefig(joinpath(@__DIR__, "Картинка №4.png"))


# function peaks_still_found(σ)
#     noisy_half = abs.(fft(x .+ σ .* noise))[1:length(x) ÷ 2]
#     main_found = argmax(noisy_half) == mountainmaximumindex1

#     masked_half = copy(noisy_half)
#     masked_half[max(mountainmaximumindex1 - 10, 1) : mountainmaximumindex1 + 10] .= 0
#     weak_found = abs(argmax(masked_half) - mountainmaximumindex2) <= 1
#     return main_found, weak_found
# end

# for σ in vcat(0.1:0.02:0.5, 1.0:1.0:10.0)
#     main_found, weak_found = peaks_still_found(σ)
#     println("σ = $(round(σ, digits=2)): большой пик = $main_found, маленький = $weak_found")
# end

# E_weak = 2 * A[mountainmaximumindex2]^2 / length(x)
# println("E_x = $E_x, E_weak = $E_weak")
# for σ in (σ_visible, σ_hidden)
#     E_noise = sum(abs2, σ .* noise)
#     println("σ = $σ: E_noise/E_x = $(E_noise / E_x), E_noise/E_weak = $(E_noise / E_weak)")
# end


# function half_spectrum(signal, step)
#     n = length(signal)
#     frequencies = (0:n ÷ 2 - 1) ./ (n * step)
#     return frequencies, abs.(fft(signal))[1:n ÷ 2]
# end

# # Картинка №5: алиасинг
# Ω2_aliased = 100.0
# signal_aliased = x .+ A_added .* cos.(Ω1 .* t) .+ (2 * A_added) .* cos.(Ω2_aliased .* t)
# frequencies_aliased, spectrum_aliased = half_spectrum(signal_aliased, Δt)
# println("Видимая частота Ω2: $(2 * Ω_nyquist - Ω2_aliased) рад/с, это $((2 * Ω_nyquist - Ω2_aliased) / 2π) Гц")
# plot(frequencies_aliased, spectrum_aliased,
#      minorgrid=true, legend=false, xlabel=L"f, Гц", ylabel=L"|Z_k|")
# savefig(joinpath(@__DIR__, "Картинка №5.png"))

# # Картинка №6: 512 против 256 отсчётов
# Ω1_decimated, Ω2_decimated = 20.0, 60.0
# signal_full = x .+ A_added .* cos.(Ω1_decimated .* t) .+ (2 * A_added) .* cos.(Ω2_decimated .* t)
# signal_even = signal_full[1:2:end]
# Ω_nyquist_even = π / (2Δt)
# println("Ω_N(256) = $Ω_nyquist_even рад/с, видимая Ω2 при 256: $(2 * Ω_nyquist_even - Ω2_decimated) рад/с")

# frequencies_full, spectrum_full = half_spectrum(signal_full, Δt)
# frequencies_even, spectrum_even = half_spectrum(signal_even, 2Δt)
# plot(plot(frequencies_full, 
#           spectrum_full, 
#           minorgrid=true, 
#           legend=false,
#           title="512 отсчётов", 
#           xlabel=L"f, Гц", 
#           ylabel=L"|Z_k|"
#         ),
#      plot(frequencies_even, 
#           spectrum_even, 
#           minorgrid=true, 
#           legend=false,
#           title="256 отсчётов", 
#           xlabel=L"f, Гц", 
#           ylabel=L"|Z_k|",
#           bottom_margin=5Plots.mm,
#           left_margin=5Plots.mm
#         ),
#      layout=(1, 2), size=(1000, 400))
# savefig(joinpath(@__DIR__, "Картинка №6.png"))