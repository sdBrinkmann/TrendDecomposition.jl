println("Testing...")

using Random, Distributions, Statistics, Test
using Lasso
using TrendDecomposition

Random.seed!(7886)

ϵ = rand(Normal(0, 16), 200)

ζ = rand(Normal(0, 1), 200)

μ = zeros(200)
β = zeros(200)


for t in 2:200
    β[t] = β[t-1] + ζ[t]
end

for t in 2:200
    μ[t] = μ[t-1] + β[t-1]
end



x = range(1, 200, 200)

y = μ + ϵ


q = 1 / 16^2
λ = 1 / q


@testset "Iteration hpFilter" begin
    @test hpFilter(y, λ) ≈ hpFilter(y, λ, 1)
    #@test HP(HP(y, λ), λ) == HP(y, λ, 2)

end

@testset "Equivalence hpFilter" begin
    @test hpFilter(y, 0) == y
    @test hpFilter(y, λ) == bohlmannFilter(y, 2, λ)
    @test bhpFilter(y, λ) ≈ hpFilter(y, λ)
end

@testset "Errors hpFilter" begin
    @test_throws AssertionError hpFilter([1], λ)
    @test_throws AssertionError bhpFilter([1], λ)
    @test_throws AssertionError bohlmannFilter([1], 1, λ)
end


## Testing Moving Averages

x = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]

weights = [.2, .1, .7]


@testset "Equivalence rollingAverage" begin
    @test rollingAverage(x, 3, weights, centered = true, offset=-1) ==
        rollingAverage(x, 3, weights, centered=false)
     @test rollingAverage(x, 3, centered = true, offset=-1) ==
        rollingAverage(x, 3, centered=false)
    @test rollingAverage(x, 5, [.2, .2, .2, .2, .2]) ≈ rollingAverage(x, 5)
end

@testset "Result correctness rollingAverage" begin
    @test rollingAverage(x, 5)[1] == sum(x[1:3]) / 3
    @test rollingAverage(x, 3)[5] == sum(x[4:6]) / 3
    @test rollingAverage(x, 3)[10] == sum(x[9:10]) / 2
    @test rollingAverage(x, 5, centered = false)[10] == sum(x[6:10]) / 5
    @test rollingAverage(x, 5, centered = false, offset=1)[10] == sum(x[7:10]) / 4
    @test rollingAverage(x, 5, offset=-2)[1] == x[1]
    @test rollingAverage(x, 5, offset=2)[5] == sum(x[5:9]) / 5
    
    @test rollingAverage(x, 3, weights)[1] == sum(x[1:2], weights[2:3] / sum(weights[2:3]))
    @test rollingAverage(x, 3, weights)[5] == sum(x[4:6], weights)
end


@testset "Errors rollingAverage" begin
    @test_throws AssertionError rollingAverage(x, 20)
    @test_throws AssertionError rollingAverage(x, 5, offset=5)
    @test_throws AssertionError rollingAverage(x, 5, offset=-5)
    @test_throws AssertionError rollingAverage(x, 3, weights, offset=5)
    @test_throws AssertionError rollingAverage(x, 3, weights, centered=false, offset=-1)
    @test_throws AssertionError rollingAverage(x, 3, centered=false, offset=-1)
    @test_throws AssertionError rollingAverage(x, 4, weights, offset=5)
    @test_throws AssertionError rollingAverage(x, 2, weights, offset=5)
end

@testset "maSeason" begin
    @test maSeason([1, 2], 2) == [1, 2]
    @test maSeason([1, 2, 1, 2, 1, 2, 1, 2], 2) == [1, 2]
    @test maSeason([1, 2, 1, 2, 1, 2, 1, 2], 2, repeating=true) == [1, 2, 1, 2, 1, 2, 1, 2]
    @test maSeason([1, 2, 3, 4, 1, 2, 3, 4], 4) == [1, 2, 3, 4]
end


@testset "EWMA" begin
    @test all(x -> x == y[2] - y[1], holtLinear(y, 0.5, 0.0)[2][2:end, 2])
    @test holtLinear(y, 1.0, 0.5)[2][2:end, 1] == y[2:end]

    @test all(x -> x == y[2] - y[1], holtWinters(y, 0.5, 0.0, 0.5, 1)[2][2:end, 2])
    @test holtWinters(y, 1.0, 0.5, 0.5, 1)[2][2:end, 1] == y[2:end]

    @test brownLinear(y, 1.0; φ = 0.8)[2][3, 2] == (y[2] - y[1]) * 0.8
    @test holtLinear(y, .5, 0.0, φ = 0.8)[2][3, 2] == (y[2] - y[1]) * 0.8  
end

@testset "expSmooth" begin
    sm = expSmoothing([1, 2, 3], 0.5)
    cal = ones(3)
    cal[1] = 0.5
    cal[2] = 0.5 * cal[1] + 0.5 * 2
    cal[3] = 0.5 * cal[2] + 0.5 * 3
    @test cal == sm
end

@testset "EWMA forecasting" begin
    f = holtLinear(y, .84, .84, h = 4) 
    @test f[1][(end-3):end] == [f[2][end, 1] + j * f[2][end, 2] for j in 1:4]

    f = brownLinear(y, .84, h = 4) 
    @test f[1][(end-3):end] == [f[2][end, 1] + j * f[2][end, 2] for j in 1:4]

    f = holtWinters(y, .84, .84, .84, 4, h = 4)
    S = f[2][(end-3):end, 3]
    @test f[1][(end-3):end] == [f[2][end, 1] + j * f[2][end, 2] + S[j] for j in 1:4]

    f = holtWinters(y, .84, .84, .84, 4, h = 4, model=:mul)
    S = f[2][(end-3):end, 3]
    @test f[1][(end-3):end] == [(f[2][end, 1] + j * f[2][end, 2]) * S[j] for j in 1:4]
end



@testset "Holt Brown equivalence" begin
    ω = 0.8

    λ1 = 1 - ω^2
    λ2 = (1 - ω) / (1 + ω)

    res1 = brownLinear(y, ω)
    res2 = holtLinear(y, λ1, λ2)

    @test all(res1[1][3:end] .≈ res2[1][3:end])
    @test all(res1[2][3:end,1] .≈ res2[2][3:end,1])
    @test all(res1[2][3:end,2] .≈ res2[2][3:end,2])

    res3 = brownLinear(x, ω, startValues = (.5, .5))
    res4 = holtLinear(x, λ1, λ2, startValues = (.5, .5))

    @test all(res3 .≈ res4)   
end


@testset "Optimization" begin
    f, D, λ = holtWinters(y, 4)
    f1, D1 = holtWinters(y, λ[1], λ[2], λ[3], 4, φ = λ[4])
    @test f[3:end] == f1[3:end]
    @test D[3:end, :] == D1[3:end, :]

    f, D, λ = holtWinters(y, 4, φ = 1.0)
    f1, D1 = holtWinters(y, λ[1], λ[2], λ[3], 4)
    @test f[3:end] == f1[3:end]
    @test D[3:end, :] == D1[3:end, :]

    f, D, λ = holtLinear(y)
    f1, D1 = holtLinear(y, λ[1], λ[2], φ = λ[3])
    @test f[3:end] == f1[3:end]
    @test D[3:end, :] == D1[3:end, :]

    f, D, λ = holtLinear(y, φ = 1.0)
    f1, D1 = holtLinear(y, λ[1], λ[2])
    @test f[3:end] == f1[3:end]
    @test D[3:end, :] == D1[3:end, :]

    f, D, λ = brownLinear(y)
    f1, D1 = brownLinear(y, λ[1], φ = λ[2])
    @test f[3:end] == f1[3:end]
    @test D[3:end, :] == D1[3:end, :]

    f, D, λ = brownLinear(y, φ = 1.0)
    f1, D1 = brownLinear(y, λ)
    @test f[3:end] == f1[3:end]
    @test D[3:end, :] == D1[3:end, :]

end


@testset "l1TrendFiltering" begin
    string, _ = tautStringFit(y, 100_000)
    @test all(string .≈ mean(y))
    @test all(trendADMM(y, 100_000, m=1, ϵ_abs=1.e-8, ϵ_rel=1.e-7) .≈ mean(y))
    @test all(fusedADMM(y, 100_000, m=1) .≈ mean(y))
    @test all(string .≈ mean(y))
    
    te, _ = tautStringFit(y, 0)
    @test isapprox(te, y, atol=0.001)
    
    a = tautStringFit(y, 100)[1]
    b = tautADMM(y, 100, m=1)
    @test a == b

    @test tautStringFit(y, 100, optimize=true)[1] == tautADMM(y, 100, m=1, opt=true)

    taut = tautADMM(y, 100, m=2)
    res = trendADMM(y, 100, m=2)
    fu = fusedADMM(y, 100, m=2)
    @test isapprox(res, fu, atol=5)
    @test isapprox(res, taut, atol=5)
    @test isapprox(taut, fu, atol=0.01)

end



@testset "l1TrendFiltering DomainError" begin

    @test_throws DomainError tautStringFit(y, -1)

    @test_throws DomainError tautADMM(y, -1)
    @test_throws DomainError trendADMM(y, -1)
    @test_throws DomainError fusedADMM(y, -1)

    @test_throws DomainError tautADMM(y, 1, m=0)
    @test_throws DomainError trendADMM(y, 1, m=0)
    @test_throws DomainError fusedADMM(y, 1, m=0)

    @test_throws DomainError tautADMM(y, 1, ρ=-1)
    @test_throws DomainError trendADMM(y, 1, ρ=-1)
    @test_throws DomainError fusedADMM(y, 1, ρ=-1)
end


@testset "Autocovariance" begin
    c1 = autoCovariance(y, 200)
    c2 = autoCovariance(y, 200, method=:fourier)
    @test c1 ≈ c2
    c, _ = autoCovariance(y, 200, method=:fourier, demean=true, covar=true)
    @test c ≈ cov(y, corrected=false)
    @test autoCovariance(y, 200, demean=true) == autoCovariance(y .- mean(y), 200)
end


@testset "arSpectrum" begin
    (a1, a2) = arSpectrum(y)
    (p, σ) = arBurg(y, 3)
    (a3, a4) = arSpectrum(p, σ, T=200)
    @test a4 ≈ a2

    (a1, a2) = arSpectrum(y, method=:ols)
    (p, σ) = arOLS(y, 3)
    (a3, a4) = arSpectrum(p, σ, T=200)
    @test a4 ≈ a2

    (a1, a2) = arSpectrum(y, method=:yuleWalker)
    (p, σ) = arYuleWalker(y, 3)
    (a3, a4) = arSpectrum(p, σ, T=200)
    @test a4 ≈ a2
end

@testset "Autoregressive Models" begin 
    yW = arDurbinLevinson(y, 3)
    DL = arYuleWalker(y, 3)
    @test yW[1] ≈ DL[1]
    @test yW[2] ≈ DL[2]
    
    #ols = arOLS(y, 3)
    #burg = arBurg(y, 3)
    #@test ols[1]

    @test_throws DomainError arOLS(y, -1)
    @test_throws DomainError arBurg(y, -1)
    @test_throws DomainError arYuleWalker(y, -1)
    @test_throws DomainError arDurbinLevinson(y, -1)

    @test_throws DomainError arOLS(y, 0)
    @test_throws DomainError arBurg(y, 0)
    @test_throws DomainError arYuleWalker(y, 0)
    @test_throws DomainError arDurbinLevinson(y, 0)
end


@testset "Beveridge Nelson Decomposition" begin
    res1 = beveridgeNelson(y, 3)
    res2 = beveridgeNelson(y, 3, method=:Miller)
    @test res1[4:end] != res2[4:end]
    dif = res2[4] - res1[4]
    @test isapprox(res1[4:end], (res2[4:end] .- dif), atol=0.1)
    bnD = TrendDecomposition.bnNewbold(y, 3)
    bnD1 = TrendDecomposition.bnNewbold2(y, 3)
    @test isapprox(bnD[5:end],bnD1[5:end], atol=0.1)
    
    phi, theta, _ = armaNR(y[2:end] .- y[1:199], 1, 1)
    @test beveridgeNelson(y, phi, theta)[2:end] == beveridgeNelson(y, 1, 1)[2:end]
    
end


@testset "ARMA" begin
    coef, _ = arYuleWalker(y, 1)
    β, α, _ = armaNR(y, 1, 1, iter=0)
    @test α == [0.4]
    @test β == coef

    α, _ = maNR(y, 1, iter=0)
    @test α == [0.2]

    f = armaForecast(y, coef, [0.])

    f == coef * y[end] .+ (mean(y) * (1 .- coef))
    armaForecast(y, [0.0], [0.5]) == maForecast(y, [0.5])


    @test arStationarity([1.2, 3.0]) == false
    @test arStationarity([0.2, .5]) == true

    @test maInvertibility([10, 30]) == false
    @test maInvertibility(maInvertible([10, 30])) 

    Y = [3.24, 1.643, 2.521, 3.122, 3.788, 2.706, 4.016, 5.656,
         6.467, 7.047, 4.284, 2.587, -0.421, 0.149, -1.012]

    ϕ1, θ1, _ = armaJones(Y, 1, 2, method=:LBFGS)
    ϕ2, θ2, _ = armaJones(Y, 1, 2)
    ϕ3, θ3, _ = armaJones(Y, 1, 2, method=:Box)

    @test isapprox(ϕ1, ϕ2, atol=0.01)
    @test isapprox(θ1, θ2, atol=0.01)
    
    @test isapprox(θ1, θ3, atol=0.01)
    @test isapprox(ϕ1, ϕ3, atol=0.01)

    @test_throws ArgumentError armaJones(Y, 1, 2, method=:else)
    
    
    a = [0.8]
    b = [0.6, 0.58]
    c = calPsi(1, 2, a, b)
    S = TrendDecomposition.manCov(1, 2, a, b, c)

    T = [10.988 10.202 8.742;
     10.202 9.988 8.802;
        8.742 8.802 8.082]

    @test isapprox(T, S, atol=0.1)

   
end
