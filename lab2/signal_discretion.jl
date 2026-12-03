    using Plots
    using FFTW
    using LaTeXStrings
    using Random

    # 1 пункт
    const filepath = "C:/sdc_labs/lab2/Sa66.txt"

    Δt  = parse(Float64, split(readline(filepath), ':')[2])  # шаг дискретизации
    originalsignal = parse.(Float64, readlines(filepath)[2:end])  # сами сигналы

    @assert length(originalsignal) == 512

    println("Шаг дискретизации Δt = $Δt, длительность сигнала: $(length(originalsignal))\n\n")
    originalsignalplot = plot(Δt .* (0:length(originalsignal) - 1), originalsignal, 
                                minorgrid=true, 
                                label="Исходный сигнал в дискретной форме", 
                                xlabel=L"t, \mathrm{с} ", ylabel=L"x(t)", 
                                legend=:outertop
                            )
    display(originalsignalplot)
    savefig(originalsignalplot, joinpath(@__DIR__, "Картинка №0_Исходный сигнал в дискретной форме.png"))


    # 2. ДПФ
    spectrum = fft(originalsignal)
    # 3. модули, они же гармонические составляющие сигнала
    spectrummodulus = abs.(spectrum)
    # 4. график полученного вещественного сигнала
    spectrumplot = plot(0:length(spectrummodulus) - 1, spectrummodulus, 
                                minorgrid=true, label="Спектр", 
                                xlabel=L"k", ylabel=L"|X_k|", legend=:outertop
                            )
    display(spectrumplot)
    savefig(spectrumplot, joinpath(@__DIR__, "Картинка №1_Массив модулей спектра.png"))

    # 5. частоты гармонических составляющих вещественного аналогового сигнала
    spectrum_modulus_first_maximum_index = argmax(spectrummodulus[1:length(spectrummodulus) ÷ 2])
    eps_for_deleted_neighbourhood = 3
    spectrum_modulus_without_first_maximum_index = copy(spectrummodulus)

    leftborderindex = max(1, spectrum_modulus_first_maximum_index - eps_for_deleted_neighbourhood)
    rightborderindex = min(spectrum_modulus_first_maximum_index + eps_for_deleted_neighbourhood, length(spectrummodulus))
    spectrum_modulus_without_first_maximum_index[leftborderindex:rightborderindex] .= 0
    spectrum_modulus_second_maximum_index = 
        argmax(spectrum_modulus_without_first_maximum_index[1:length(spectrummodulus) ÷ 2])

    window_duration = length(originalsignal)Δt
    fₛ = 1 / Δt
    f(k) = k / (window_duration)
    ω(k) = 2π * f(k)

    fgrid = (0:length(originalsignal) ÷ 2 - 1) ./ (length(originalsignal)Δt)
    annotatedspectrummodulus = plot(fgrid,
                                    spectrummodulus[1:length(originalsignal) ÷ 2], 
                                    minorgrid=true, label="Спектр", 
                                    xlabel=L"f, \mathrm{Гц}", ylabel=L"|X_k|", 
                                    ylims=(0, 1.3 * maximum(spectrummodulus[1:length(originalsignal) ÷ 2])), 
                                    legend=:topright,
                                    title="Гармонических компонент: 2"
                                )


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

    # ----------- 2 часть -----------
    # 7. сгенерить шум и добавить к исходному сигналу, потом найти порог, 
    # после которого не различить сигнал более слабую гармонику, 
    # сравнить энергии
    Random.seed!(67)
    noise = randn(length(originalsignal))
    σs = [2.0, 5.0, 8.0, 8.25, 8.5, 10.0]

    # добавляем шум к исходному сигналу с помощью заранее заданные σs 
    # и сохраняем графики в массив для красивого вывода лейаутом
    noisyplots = []
    for σ in σs
        noisysignal = originalsignal .+ σ .* noise
        noisyspectrum = abs.(fft(noisysignal))[1:length(originalsignal) ÷ 2]
        noisyspectrumplot = plot(fgrid, noisyspectrum, minorgrid=true,
                                    label="Спектр", legend=:top, title="σ = $σ",
                                    ylims=(0, 2 * maximum(spectrummodulus[1:length(originalsignal) ÷ 2])),
                                    xlabel=L"f, Гц", ylabel=L"|Y_k|", 
                                )
        push!(noisyplots, noisyspectrumplot)
    end

    noisylayout = plot(noisyplots..., layout=(2, 3), size=(1000, 600))
    savefig(noisylayout, joinpath(@__DIR__, "Картинка №3_Спектры с добавлением шумов.png"))
    display(noisylayout)


    # то же, что и раньше, только сжато:
    # добавляем шум к исходному сигналу, применяем ДПФ, 
    # находим модуль половины спектра, зануляем первый пик и находим индекс второго
    function noisypeakindex(σ)
        noisymodulus = abs.(fft(originalsignal .+ σ .* noise))[1:length(originalsignal) ÷ 2]
        noisymodulus[leftborderindex:rightborderindex] .= 0
        return argmax(noisymodulus)
    end

    # увидели, что на переходе с 8.25 на 8.5 слабая гармоника теряется на графике
    # теперь ищем более приближённо, при каком σ слабый сигнал становится неотличим от шума
    for σ in 8.25:0.01:8.5
        foundindex = noisypeakindex(σ)
        println("σ = $σ: найденный индекс = $foundindex (без шума $spectrum_modulus_second_maximum_index)\n",
                abs(foundindex - spectrum_modulus_second_maximum_index) <= 1 ?
                    "слабая гармоника найдена, f = $(round(f(foundindex - 1), digits=3)) Гц\n" :
                    "вместо слабой гармоники найден шум, f = $(round(f(foundindex - 1), digits=3)) Гц (k = $(foundindex - 1))\n", 
                "E_шума /E_сигнала = $(round(sum(abs2, σ .* noise) / sum(abs2, originalsignal), digits=2))\n")
    end


    σthreshold = first(σ for σ in 1.0:0.01:12.0 if noisypeakindex(σ) != spectrum_modulus_second_maximum_index)
    σlastgood = round(σthreshold - 0.01, digits=2)
    weakharmonicenergy = 2 * sum(abs2, 
                            spectrummodulus[spectrum_modulus_second_maximum_index - 
                                eps_for_deleted_neighbourhood:spectrum_modulus_second_maximum_index + 
                                eps_for_deleted_neighbourhood]) / 
                                length(originalsignal)
    println("Порог: \nσ = $σlastgood, E_шума/E_сигнала = $(round(sum(abs2, σlastgood .* noise) / sum(abs2, originalsignal), digits=2))")
    println("σ = $σlastgood, E_шума/E_слабой_гармоники = $(round(sum(abs2, σlastgood .* noise) / weakharmonicenergy, digits=2))\n\n")

    for (σ, picturename) in ((σlastgood, "Картинка №4_Наложенный на сигнал шум, до момента слияния гармоники с шумом"),
                            (σlastgood, "Картинка №4а_Шум на пороге, слабая гармоника ещё держится"),
                            (σthreshold, "Картинка №4б_Шум выше порога, слабая гармоника слилась с шумом"))
        noisymodulus = abs.(fft(originalsignal .+ σ .* noise))[1:length(originalsignal) ÷ 2]
        
        noisyplot = plot(fgrid, noisymodulus, minorgrid=true,
                        label="Спектр", legend=:topright,
                        xlabel=L"f, \mathrm{Гц}", ylabel=L"|Y_k|",
                        title="σ = $σ, E_шума/E_сигнала = $(round(sum(abs2, σ .* noise) / sum(abs2, originalsignal), digits=2))",
                        ylims=(0, 1.3 * maximum(noisymodulus)))
        
        if picturename != "Картинка №4_Наложенный на сигнал шум, до момента слияния гармоники с шумом"
            vline!(noisyplot, [f(spectrum_modulus_second_maximum_index - 1)],
                    linestyle=:dash, 
                    label="f слабой гармоники = $(round(f(spectrum_modulus_second_maximum_index - 1), digits=2)) Гц"
                )
            if σ == σthreshold
                vline!(noisyplot, [f(noisypeakindex(σthreshold) - 1)],
                        linestyle=:dot, 
                        label="f нового пика из шума = $(round(f(noisypeakindex(σ) - 1), digits=2)) Гц"
                    )
            end
        end
            
        savefig(noisyplot, joinpath(@__DIR__, picturename * ".png"))
        display(noisyplot)
    end

    energyplot = bar(["Сигнал", "Помеха (σ = $σlastgood)", "Слабая гармоника"],
                    [sum(abs2, originalsignal), 
                        sum(abs2, σlastgood .* noise),
                        weakharmonicenergy
                    ],
                    legend=false, ylabel=L"E",
                    title="E_помехи ≈ $(round(sum(abs2, σlastgood .* noise) / sum(abs2, originalsignal), digits=1)) × E_сигнала")
    savefig(energyplot, joinpath(@__DIR__, "Картинка №5_Отношение энергий сигнала и помехи.png"))
    display(energyplot)


    # 9. прибавить новый сигнал x(t) = Acos(Ω₁t) + 2Acos(Ω₂t), Ω₁<Ω₂ к исходному
    addedsignal(Ω₁, Ω₂, A) = A .* cos.(Ω₁ .* Δt .* (0:length(originalsignal) - 1)) .+
                            2A .* cos.(Ω₂ .* Δt .* (0:length(originalsignal) - 1))

    visiblefrequency(Ω, fₛ=fₛ) = Ω / 2π > fₛ / 2 ? fₛ - Ω / 2π : Ω / 2π

    function spectrum_with_added_plot(Ω₁, Ω₂, A)
        newsignal = originalsignal .+ addedsignal(Ω₁, Ω₂, A)
        modulus = abs.(fft(newsignal))[1:length(originalsignal) ÷ 2]
        newspectrummodulusplot = plot(fgrid, modulus,
                        minorgrid=true, label="Спектральная характеристика сигнала", 
                        xlabel=L"f, \mathrm{Гц}", ylabel=L"|X_k|", legend=:top,
                        title="Гармоническая характеристика нового сигнала",
                        titlefontsize=10, ylims=(0, 1.35 * maximum(modulus)))
        vline!(newspectrummodulusplot, [f(spectrum_modulus_first_maximum_index - 1), f(spectrum_modulus_second_maximum_index - 1)],
                            linestyle=:dash, color=:purple, label="исходные гармоники")
        vline!(newspectrummodulusplot, [visiblefrequency(Ω₁), visiblefrequency(Ω₂)], 
                linestyle=:dot, color=:red, label="добавленные гармоники")

        return plot(plot(Δt .* (0:length(newsignal) - 1), newsignal,
                        minorgrid=true, label="Дискретный сигнал", 
                        xlabel=L"t, \mathrm{с}", ylabel=L"x(t)", legend=:top,
                        title="Исходный сигнал + новый x(t) = A·cos(Ω₁t) + 2A·cos(Ω₂t), A = $A\nΩ₁ = $(round(Ω₁, digits=2)), Ω₂ = $(round(Ω₂, digits=2)) рад/с",
                        titlefontsize=10),
                    newspectrummodulusplot,
                    layout=(1,2), size=(1100, 500),
                    plot_title="A = $A, Ω₁ = $(round(Ω₁, digits=2)), Ω₂ = $(round(Ω₂, digits=2)) рад/с",
                    )
    end

    A₁ = 2spectrummodulus[spectrum_modulus_first_maximum_index] / length(originalsignal)
    A₂ = 2spectrummodulus[spectrum_modulus_second_maximum_index] / length(originalsignal)
    println("|Xₗ| = $(spectrummodulus[spectrum_modulus_first_maximum_index])")
    println("|Xₘ| = $(spectrummodulus[spectrum_modulus_second_maximum_index])\n")
    println("fₗ = $(f(spectrum_modulus_first_maximum_index - 1))")
    println("fₘ = $(f(spectrum_modulus_second_maximum_index - 1))\n")
    println("fₛ = $fₛ Гц, граница Найквиста fₛ / 2 = $(fₛ / 2) Гц\n")
    println("Амплитуды гармоник сигнала: \n\tA₁ = $A₁\tA₂ = $A₂\n\n")


    for (Ω₂, plotname) in ((ω(255), "Картинка №6_Новый сигнал и его спектральная характеристика, новый пик у границы Найквиста.png"),
                            (ω(500), "Картинка №7_Алиасинг, порядок пиков изменился"))
            newsignalplot = spectrum_with_added_plot(ω(30), Ω₂, 1.9)
            savefig(newsignalplot, joinpath(@__DIR__, plotname))
            display(newsignalplot)
    end

    for k_Ω₂ in (255, 256, 257, 300, 500, 512)
        println("k_Ω₂ = $k_Ω₂, Ω₂ = $(round(ω(k_Ω₂), digits=2)) рад/с, f = $(round(f(k_Ω₂), digits=3)) Гц =>",
        ω(k_Ω₂) > π / Δt ?
            " алиасинг, на спектре f = $(round(visiblefrequency(ω(k_Ω₂)), digits=3)) Гц, ячейка $(length(originalsignal) - k_Ω₂)" :
            " без алиасинга!!"
        )
    end



    function spectrum_by_decimation(Ω₁, Ω₂, A, decimation)
        newsignal = (originalsignal .+ addedsignal(Ω₁, Ω₂, A))[1:decimation:end]
        f_s = fₛ / decimation
        modulus = abs.(fft(newsignal))[1:length(newsignal) ÷ 2]


        spectrumpartplot = plot(fgrid[1:length(newsignal) ÷ 2], modulus,
                                minorgrid=true, label="Спектр", 
                                xlabel=L"f, \mathrm{Гц}", ylabel=L"|X_k|", 
                                legend=:top,
                                title="$(length(newsignal)) отсчётов, граница Найквиста: $(round(f_s / 2, digits=3)) Гц, разреженность: $decimation",
                                titlefontsize=10, ylims=(0, 1.35 * maximum(modulus)))
        vline!(spectrumpartplot, 
                [visiblefrequency(ω(spectrum_modulus_first_maximum_index - 1), f_s), 
                visiblefrequency(ω(spectrum_modulus_second_maximum_index - 1), f_s)],
                linestyle=:dash, color=:purple, label="исходные гармоники")
        vline!(spectrumpartplot, 
                [visiblefrequency(Ω₁, f_s), visiblefrequency(Ω₂, f_s)], 
                linestyle=:dot, color=:red, label="добавленные гармоники")

        return spectrumpartplot
    end

    decimation_plot = plot(spectrum_by_decimation(ω(100), ω(250), 1.9, 1),
                            spectrum_by_decimation(ω(100), ω(250), 1.9, 2),
                            spectrum_by_decimation(ω(100), ω(250), 1.9, 3),
                            layout=(3,1), size=(600,1500),
                            plot_title="Ω₁ = $(round(ω(100), digits=3)), Ω₂ = $(round(ω(250), digits=3)) рад/с, A=1.9"
                            )
    savefig(decimation_plot, joinpath(@__DIR__, "Картинка №8_Разреженность_512 против 256 против 170.png"))
    display(decimation_plot)