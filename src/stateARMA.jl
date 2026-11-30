



function initCov(p :: Int, q :: Int, ϕ::Vector, θ::Vector, ψ::Vector)
    m = max(p, q+1)
    
    function index(index :: Int)
        if index == 0
            return 1
        elseif index > 0
            return index + 1
        else
            return abs(index) + 1
        end
    end

    R = 1. * Matrix(I, p+1, p+1)
    for i in 1:(p+1)
        for j in 1:p
            R[i, index(i-j-1)] += -ϕ[j]
        end
    end

    C = zeros(Float64, p+1)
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

    S = zeros(Float64, max(p+1, m))    
    S[1:p+1] .= R \ C
 
    if q > p
        for i in p+2:q+1
            for j in 1:p
                S[i] += ϕ[j] * S[i-j]
            end
            for k in (i-1):q
                if i-1-k == 0
                    S[i] += θ[k]
                else
                    S[i] += θ[k] * ψ[i-1-k]
                end
            end
            
        end
    end
    
    P = zeros(m, m)
    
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
    calPsi(p::Int, q::Int, ϕ::Vector, θ::Vector)

Calculates parameters of infinite moving average representation of an ARMA(p, q) model
up to lag max(p, q). ψ₀ is not included, which is 1 in any case.

Returns (max(p, q) x 1) vector of parameters. 

"""
function calPsi(p::Int, q::Int, ϕ::Vector, θ::Vector)
    ψ = zeros(Float64, max(q, p))
    ψ[1] = ϕ[1] + θ[1]
    for i in 2:q
        ψ[i] = θ[i]
        for j in 1:min(i, p)
            if i - j == 0
                ψ[i] += ϕ[j] 
            else
                ψ[i] += ϕ[j] * ψ[i-j]
            end
        end
    end

    if q < p
        for i in (q+1):p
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


function armaStateML(x :: Vector, p :: Int, q :: Int, ϕ::Vector, θ::Vector; R::Float64=0.0)
    n :: Int = length(x)
    m :: Int  = max(p, q + 1)

    F = zeros(Float64, m, m)
    for i in 1:m-1
        F[i, i+1] = 1.0
    end

    if p > 0
        for i in 1:p
            F[m, m-i+1] = ϕ[i]
        end
    end
   
    Z = zeros(Float64, m)
    g = Vector{Float64}(undef, m);
    ϵ :: Float64 = 0.0
    V :: Float64 = 0.0

    sumVar :: Float64 = 0.0
    SSQ :: Float64 = 0.0

    ψ = calPsi(p, q, ϕ, θ)  
    G = [1; ψ]
    GG = G * G'
    
    P = initCov(p, q, ϕ, θ, ψ)

    pZ = Vector{Float64}(undef, m)
    pP = zeros(Float64, m, m)
    K = Vector{Float64}(undef, m)
    Tmp = zeros(Float64, m, m)
    tmpV = Vector{Float64}(undef, m)
    
    for i in 1:n       
        # Predict State Z
        mul!(pZ, F, Z)
        ϵ = x[i] - pZ[1]
        
        # Predict Variance P
        #pP = F * P * F' + GG
        mul!(Tmp, F, P)
        mul!(pP, Tmp, F')
        pP .+= GG

        # Update state Z
        #K = (pP[:, 1] ./ (pP[1, 1] + R))
        mul!(K, @view(pP[:, 1]), 1 / (pP[1, 1] + R))
        
        #Z = pZ + K * ϵ
        mul!(Z, K, ϵ)
        Z .+= pZ
        
        # Update Variance P
        #println(G * H * pP)       
        #P = pP - K *  H * pP
        
        for i in 1:m
            K[i] = -K[i]
        end
        tmpV .= @view(pP[1, 1:m])
        mul!(P, K, tmpV')
        P .+= pP
        
        V = pP[1, 1] + R
        sumVar += log(V)
        SSQ += ϵ * ϵ / V
    end
    
    return sumVar + n * log(SSQ)  
end



function transPara(para :: Vector; op = -)
    n = length(para)
  
    A = zeros(n, n)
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

function backPara(para :: Vector; op = +)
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
        u[i] = log((1 + A[i, i]) / (1 - A[i, i]))
    end
    
    return u
end


"""
    armaJones(y::Vector, p::Int, q::Int; ϕ::Vector=[-1.], θ::Vector=fill(0.2, q))

Estimates an ARMA(p, q) model using a state spaced based approach to estimate
the ML function and is optimized with optim.jl. 

Both p and q have to be greater equal than one.

Returns a tuple, (ϕ, θ) where ϕ and θ are the vectors containing the p AR and q MA coefficients respectively.
"""
function armaJones(y::Vector, p::Int, q::Int; ϕ::Vector=[-1.], θ::Vector=fill(0.2, q))   

    if q < 1
        throw(DomainError(q, "Order q and p both have to be a positive integer"))
    end

    if p < 1
        throw(DomainError(p, "Order q and p both have to be a positive integer"))
    end

    
    A = zeros(p, p)
    
    function optARMA(parms :: Vector)
        transPara!(parms[1:p], A, p)
        return  armaStateML(y, p, q, A[p, 1:p], parms[p+1:end])# transPara(parms[p+1:end], op= +))
    end
  
    if ϕ == [-1.] 
        phi, _ = arDurbinLevinson(y, p)
        startVal = vcat(backPara(phi), θ) #backPara(θ, op=-))
    else
        startVal = vcat(backPara(ϕ), θ) #backPara(θ, op=-))
    end
 

    res = optimize(optARMA, startVal)#, method=BFGS())
    return (transPara(res.minimizer[1:p]), res.minimizer[p+1:end]) #transPara(res.minimizer[p+1:end], op= +))
end



"""
    arStationary(ϕ :: Vector)

Tests whether an autoregressive process with given parameters ϕ₁,ϕ₂,..,ϕₚ
is stationary.

Returns a boolean.

"""
function arStationary(ϕ :: Vector)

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

