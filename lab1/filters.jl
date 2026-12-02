using Plots

function Hre(c, w)
    s = 0.0
    for k in 0:length(c)-1
        s = s + c[k+1]*cos(k*w)
    end
    return s
end

function Him(c, w)
    s = 0.0
    for k in 0:length(c)-1
        s = s - c[k+1]*sin(k*w)
    end
    return s
end

function phase(x, y)
    x = round(x, digits=10)
    y = round(y, digits=10)
    if x > 0
        return atan(y/x)
    elseif x < 0 && y >= 0
        return atan(y/x) + pi
    elseif x < 0 && y < 0
        return atan(y/x) - pi
    elseif y > 0
        return pi/2
    elseif y < 0
        return -pi/2
    else
        return 0.0
    end
end

w = range(-pi, pi, length=1001)
wt = [0, pi/6, pi/4, pi/3, pi/2, 2pi/3, 3pi/4, 5pi/6, pi]

h = [-1, 1, 2, 2]
println("Задание 1: H(z) = -1 + z^-1 + 2z^-2 + 2z^-3")

A1   = zeros(length(w))
psi1 = zeros(length(w))
for i in 1:length(w)
    x = Hre(h, w[i])
    y = Him(h, w[i])
    A1[i]   = sqrt(x^2 + y^2)
    psi1[i] = phase(x, y)
end

println("ω       Re H     Im H     |H|     ψ")
for wi in wt
    x = Hre(h, wi); y = Him(h, wi)
    println(round(wi, digits=4), "  ", round(x, digits=4), "  ", round(y, digits=4), "  ",
            round(sqrt(x^2+y^2), digits=4), "  ", round(phase(x, y), digits=4))
end

p1 = plot(w, A1, xlabel="ω", ylabel="|H(ω)|", title="Задание 1: АЧХ", legend=false)
p2 = plot(w, psi1, xlabel="ω", ylabel="ψ(ω)", title="Задание 1: ФЧХ", legend=false)
savefig(p1, "task1_ACHH.png")
savefig(p2, "task1_FCHH.png")
display(p1)
display(p2)

a = [2/3, 1/12, -1/12]
b = [2, -1, 1]

nmax = 30
hh = zeros(nmax+1)
for n in 0:nmax
    s = 0.0
    if n <= 2
        s = s + b[n+1]
    end
    if n >= 1
        s = s + a[1]*hh[n]
    end
    if n >= 2
        s = s + a[2]*hh[n-1]
    end
    if n >= 3
        s = s + a[3]*hh[n-2]
    end
    hh[n+1] = s
end
println("h(0..5) = ", round.(hh[1:6], digits=5))

al1 = 1/2
al2 = -1/3
p(z) = z^3 - a[1]*z^2 - a[2]*z - a[3]
println("p(1/2) = ", p(al1), ",  p(-1/3) = ", p(al2))

M = [1.0  0.0  1.0;
     al1  al1  al2;
     al1^2  2*al1^2  al2^2]
C = M \ hh[1:3]
println("C1, C2, C3 = ", C)

hform(n) = (C[1] + C[2]*n)*al1^n + C[3]*al2^n
println("Макс. расхождение: ", maximum(abs(hform(n) - hh[n+1]) for n in 0:nmax))

println("|α1| = ", abs(al1), ",  |α2| = ", abs(al2))
if abs(al1) < 1 && abs(al2) < 1
    println("Устойчива")
else
    println("Неустойчива")
end

d = [1, -a[1], -a[2], -a[3]]

A2   = zeros(length(w))
psi2 = zeros(length(w))
for i in 1:length(w)
    xN = Hre(b, w[i]); yN = Him(b, w[i])
    xD = Hre(d, w[i]); yD = Him(d, w[i])
    A2[i]   = sqrt(xN^2 + yN^2) / sqrt(xD^2 + yD^2)
    psi2[i] = phase(xN, yN) - phase(xD, yD)
end

println("ω       Re N     Im N     Re D     Im D     |H|     ψ")
for wi in wt
    xN = Hre(b, wi); yN = Him(b, wi)
    xD = Hre(d, wi); yD = Him(d, wi)
    println(round(wi, digits=4), "  ", round(xN, digits=4), "  ", round(yN, digits=4), "  ",
            round(xD, digits=4), "  ", round(yD, digits=4), "  ",
            round(sqrt(xN^2+yN^2)/sqrt(xD^2+yD^2), digits=4), "  ",
            round(phase(xN, yN) - phase(xD, yD), digits=4))
end

p3 = plot(0:nmax, hh, seriestype=:sticks, marker=:circle, xlabel="n", ylabel="h(n)",
          title="Задание 2: импульсная характеристика", legend=false)
p4 = plot(w, A2, xlabel="ω", ylabel="|H(ω)|", title="Задание 2: АЧХ", legend=false)
p5 = plot(w, psi2, xlabel="ω", ylabel="ψ(ω)", title="Задание 2: ФЧХ", legend=false)
savefig(p3, "task2_h.png")
savefig(p4, "task2_ACHH.png")
savefig(p5, "task2_FCHH.png")
display(p3)
display(p4)
display(p5)