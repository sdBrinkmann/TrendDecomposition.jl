

function manCov(p :: Int, q :: Int, ϕ::Vector, θ::Vector, ψ::Vector)
    m = max(p, q+1)
    T = eltype(ϕ[1])
    
    function index(index :: Int)
        if index == 0
            return 1
        elseif index > 0
            return index + 1
        else
            return abs(index) + 1
        end
    end

    R = one(T) * Matrix(I, p+1, p+1)
    for i in 1:(p+1)
        for j in 1:p
            R[i, index(i-j-1)] += -ϕ[j]
        end
    end
    
    C = zeros(T, p+1) 
    C[1] = 1.0   
    for j in 1:q
        C[1] += θ[j] * ψ[j]
    end 
    for i in 1:p
        for j in i:q
            if (j-i) == 0
                C[i+1] += θ[j] 
            else
                C[i+1] += θ[j] * ψ[j - i]
            end
        end
    end
  
    #δ = 0.5
    for k in p:-1:1
        factor = R[k+1, 1]
        #=
        if factor == 1.0
            println("WARNING: ", k)
            #factor = factor - sign(factor) * δ
        end
        =#
        den = 1.0 - factor^2
        K = div(k + 2, 2)
        for i in 1:K
            row = (k + 2 - i)
            for j in 1:p+1
                R[i, j] = (R[i, j] - factor * R[row, j]) / den
            end

            C[i] = (C[i] - factor * C[row]) / den
        end

        for i in (K+1):k
            row = (k + 2 - i)
            for j in 1:p+1
                R[i, j] = (R[i, j] - factor * R[row, j]) 
            end
            C[i] = C[i] - factor * C[row] 
        end        
    end
    
    S = zeros(T, max(p+1, m)) 
    sum = 0.0
    S[1] = C[1]
    for m in 2:p+1
        sum = 0.0
        for i in 1:m-1
            sum +=  S[m-i] * R[m, m-i]
        end
        S[m] = C[m] - sum
    end

    if q > p
        for i in p+2:q+1
            
            for j in 1:p
                S[i] += ϕ[j] * S[i-j]
            end
            for k in (i-1):q
                if k+1-i == 0
                    S[i] += θ[k]
                else
                    S[i] += θ[k] * ψ[k-i+1]
                end
            end
            
        end
    end
    
    P = zeros(T, m, m) 
    
    for i in 1:m
        for j in 1:i
            sum = 0.0
            if j > 1
                if i-j == 0
                    sum += 1.0
                else
                    sum += ψ[i-j]
                end
                for k in 1:(j-2)
                    sum += ψ[k] * ψ[k+i-j]
                end
            end
            P[i, j] = S[i-j+1] - sum
            P[j, i] = P[i, j]
        end
    end    
    return P   
end




"""
    calPsi(p::Int, q::Int, ϕ::Vector, θ::Vector; maxLag=max(q,p))

Calculates parameters of an infinite moving average representation of an ARMA(p, q) model
up to lag maxLag. ψ₀ is not included, which is 1 in any case.

Returns (maxLag x 1) vector of parameters. 

"""
function calPsi(p::Int, q::Int, ϕ::Vector, θ::Vector; maxLag=max(q,p))
    ψ = zeros(eltype(ϕ[1]), maxLag)
    ψ[1] = ϕ[1] + θ[1]
    for i in 2:min(q, maxLag)
        ψ[i] = θ[i]
        for j in 1:min(i, p)
            if i - j == 0
                ψ[i] += ϕ[j] 
            else
                ψ[i] += ϕ[j] * ψ[i-j]
            end
        end
    end

    if q < p || maxLag > q
        for i in (q+1):maxLag
            for j in 1:min(i, p)
                if i - j == 0
                    ψ[i] += ϕ[j] 
                else
                    ψ[i] += ϕ[j] * ψ[i-j]
                end
            end
        end    
    end
    return ψ
end


"""
    calPi(p::Int, q::Int, ϕ::Vector, θ::Vector; maxLag=max(q,p))

Calculates parameters of an infinite AR representation of an ARMA(p, q) model
up to maxLag. π₀ is not included, which is 1 in any case.

Returns (maxLag x 1) vector of parameters. 

"""
function calPi(p::Int, q::Int, ϕ::Vector, θ::Vector; maxLag=max(q,p))
    Π = zeros(eltype(ϕ[1]), maxLag)
    Π[1] = ϕ[1] + θ[1]
    for i in 2:min(p, maxLag)
        Π[i] = ϕ[i]
        for j in 1:min(i, q)
            if i - j == 0
                Π[i] += θ[j] 
            else
                Π[i] += θ[j] * Π[i-j]
            end
        end
    end

    if p < q || maxLag > p
        for i in (q+1):maxLag
            for j in 1:min(i, p)
                if i - j == 0
                    Π[i] += θ[j] 
                else
                    Π[i] += θ[j] * Π[i-j]
                end
            end
        end    
    end
    return Π
end



function armaStateML(x :: Vector, p :: Int, q :: Int, ϕ::Vector, θ::Vector; R=0.0)
    n :: Int = length(x)
    m :: Int  = max(p, q + 1)
    Ty = eltype(ϕ[1])
    
    F = zeros(Ty, m, m)
    for i in 1:m-1
        F[i, i+1] = 1.0
    end
    if p > 0
        for i in 1:p
            F[m, m-i+1] = ϕ[i]
        end
    end
   
    Z = zeros(Ty, m)
    ϵ  = 0.0
    V  = 0.0
    sumV  = 0.0
    SSQ  = 0.0

    ψ = calPsi(p, q, ϕ, θ, maxLag=m-1)
    G = [1; ψ]
    GG = G * G'
    
    #P = initCov(p, q, ϕ, θ, ψ)
    P = manCov(p, q, ϕ, θ, ψ)
    
    pZ = Vector{Ty}(undef, m)
    pP = zeros(Ty, m, m)
    K = Vector{Ty}(undef, m)
    Tmp = zeros(Ty, m, m)
    tmpV = Vector{Ty}(undef, m)
    
    for i in 1:n       
        mul!(pZ, F, Z)
        #pP = F * P * F' + GG
        mul!(Tmp, F, P)
        mul!(pP, Tmp, F')
        pP .+= GG
        if x[i] === NaN
            Z .= pZ
            P .= pP
        else
            ϵ = x[i] - pZ[1]
            
            mul!(K, @view(pP[:, 1]), 1 / (pP[1, 1] + R))            
            mul!(Z, K, ϵ)
            Z .+= pZ

            #P = pP - K *  H * pP         
            for i in 1:m
                K[i] = -K[i]
            end
            tmpV .= @view(pP[1, 1:m])
            mul!(P, K, tmpV')
            P .+= pP        
            V = pP[1, 1] + R
            sumV += log(abs(V))
            SSQ += ϵ * ϵ / V
        end
    end
    
    return (sumV + n * log(SSQ), SSQ / n)
end




function transPara(para; op = -)
    n = length(para)
    T = eltype(para[1])
    A = Matrix{T}(undef, n, n)
    A[1, 1] = tanh(para[1] / 2)

    for i in 2:n
        A[i, i] = tanh(para[i] / 2)
        for j in 1:(i-1)
            A[i, j] = op(A[i-1, j],  A[i, i] * A[i-1, i-j])
        end
    end
    return A[n, 1:n]
end

function transPara!(para :: Vector, A::Matrix, p; op = -)

    A[1, 1] = tanh(para[1] / 2)

    for i in 2:p
        A[i, i] = tanh(para[i] / 2)
        for j in 1:(i-1)
            A[i, j] = op(A[i-1, j],  A[i, i] * A[i-1, i-j])
        end
    end

end

function backPara(para; op = +)
    n = length(para)
  
    A = zeros(n, n)
    u = zeros(n)
    for i in 1:n
        A[n, i] = para[i]
    end
    for i in n:-1:2     
        for j in 1:(i-1)
            A[i-1, j] = op(A[i, j],  A[i, i] * A[i, i-j]) / (1 - A[i, i]^2)
        end
    end

    for i in 1:n
        u[i] =  atanh(A[i, i]) * 2 # log((1 + A[i, i]) / (1 - A[i, i]))
    end
    
    return u
end



"""
    armaJones(y::Vector, p::Int, q::Int; ϕ::Vector=[-1.], θ::Vector=fill(0.2, q), method=:NelderMead)

Estimates an ARMA(p, q) model using a state spaced based approach to estimate
the ML function and is optimized with optim.jl. Available methods are :NelderMead, :BFGS,
:LBFGS and :Box (box constrained LBFGS).

Both p and q have to be greater equal than one.

Given start values for ϕ by the user, input data y can have missing observations if encoded with NaN. 

Returns a tuple, (ϕ, θ, σ) where ϕ and θ are the vectors containing the AR and MA coefficients respectively and σ is the estimated variance.
"""
function armaJones(y::Vector, p::Int, q::Int; ϕ::Vector=[-1.], θ::Vector=fill(0.0, q), method=:NelderMead)   

    if q < 1
        throw(DomainError(q, "Order q and p both have to be a positive integer"))
    end

    if p < 1
        throw(DomainError(p, "Order q and p both have to be a positive integer"))
    end

    #R = 0.0
    s = 0.0
    function optARMA(parms :: Vector)
        li, s =  armaStateML(y, p, q, transPara(parms[1:p]), transPara(parms[p+1:end], op= +))

        return li
    end
    
    if ϕ == [-1.] 
        phi, _ = arDurbinLevinson(y, p)
        startVal = vcat(backPara(phi), backPara(θ, op=-))
    else
        startVal = vcat(backPara(ϕ), backPara(θ, op=-))
    end

    if (method == :NelderMead)
        res = optimize(optARMA, startVal)       
    elseif (method == :LBFGS)
        res = optimize(optARMA, startVal, LBFGS(), autodiff=:forward)  #AutoForwardDiff())
          return (transPara(res.minimizer[1:p]), transPara(res.minimizer[p+1:end], op= +), s.value)   
    elseif (method == :BFGS)
        res = optimize(optARMA, startVal, BFGS(), autodiff=:forward)
        return (transPara(res.minimizer[1:p]), transPara(res.minimizer[p+1:end], op= +), s.value) 
    elseif (method == :Box)
        function optARMA2(parms :: Vector)        
            li, s =  armaStateML(y, p, q, parms[1:p], parms[p+1:end])
            return li
        end
        res = optimize(optARMA2, -1.0, 1.0, vcat(phi, θ))
        return (res.minimizer[1:p], res.minimizer[p+1:end], s)
    else
        throw(ArgumentError("Invalid method. Valid options are :NelderMead, :fourier"))
    end

    return (transPara(res.minimizer[1:p]), transPara(res.minimizer[p+1:end], op= +), s)   
end



"""
    arStationarity(ϕ :: Vector)

Tests whether an autoregressive process with given parameters ϕ₁,ϕ₂,..,ϕₚ
is stationary.

Returns a boolean.

"""
function arStationarity(ϕ :: Vector)

    p = length(ϕ) 
    F = zeros(Float64, p, p)
    
    for i in 1:p-1
        F[i+1, i] = 1.0
    end

    if p > 0
        for i in 1:p
            F[1, i] = ϕ[i]
        end
    end
    return all(abs.(eigvals(F)) .< 1.0)
end


"""
    maInvertibility(θ :: Vector)

Tests whether a MA(q) process with given parameters θ is invertible.

Returns a boolean.

"""
function maInvertibility(θ :: Vector)

    q = length(θ) 
    C = zeros(Float64, q, q)
    
    for i in 1:q-1
        C[i+1, i] = 1.0
    end

    if q > 0
        for i in 1:q
            C[1, i] = -θ[i]
        end
    end
    return all(abs.(eigvals(C)) .< 1.0)
end



"""
    maInvertible(θ :: Vector)

Transforms MA(q) process parameters θ to invertible representation 

Returns transformed parameters θ

"""
function maInvertible(θ :: Vector)
    q = length(θ) 
    C = zeros(Float64, q, q)
    
    for i in 1:q-1
        C[i+1, i] = 1.0
    end

    if q > 0
        for i in 1:q
            C[1, i] = -θ[i]
        end
    end

    λ = eigvals(C)
    
    invert = false
    for i in 1:q
        if abs(λ[i]) > 1.
            λ[i] = 1 / λ[i]
            invert = true
        end
    end
    
    if invert == false
        return θ
    end

    if q == 1
        return λ
    elseif q == 2
        return real.([sum(-λ), prod(λ)])
    else
        
        a = [1.]

        for el in λ
            a = [a; 0] - [0; a * el]
        end
        
        return real.(a[2:end])
    end
end
