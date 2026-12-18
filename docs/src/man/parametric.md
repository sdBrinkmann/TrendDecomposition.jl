# Parametric Estimation

In general, parametric models in regards to time series analysis refer to (mixed) autoregressive and moving
average process models. Here, they are denoted in following way:

```math
	y_{t} = \sum_{i=1}^{p} \phi_{i} y_{t-i} + \sum_{i=1}^{q} \theta_{i} \epsilon_{t-i}  + \epsilon_{t},
```

where ``\phi_{i}`` are the parameters of an autoregressive process of p-th order and ``\theta_{i}``
are the parameters of an moving average process of q-th order and ``\epsilon`` denotes the error term. 

Most of the following functions are internally used by other estimators in this package, but
because of their usefullness, they can be directly called  by the user. Since for now wrapper functions
are missing for each estimation method there exists a seperate function. For the special cases q = 0, use the `ar` functions and for p = 0 use `maNR`.

## Autoregressiv Process AR(p)

```@docs
arBurg
```

```@docs
arOLS
```

```@docs
arYuleWalker
```

```@docs
arDurbinLevinson
```

## Moving Average Process MA(p)
A moving average process, abbreviated as MA(q) can be estimated by maximum likelihood using the Newton-Raphson procedure. This implementation follows Anderson[^1] work.
```@docs
maNR
```
## ARMA(p, q)

Mixed autoregressive and moving average process, abbreviated as ARMA(p, q) can be estimated by maximum likelihood using the Newton-Raphson procedure or Markovian state space representation. Both p and q have to be greater than 0.

### Newton-Raphson ML

This estimation method was proposed by Åström and Torsten[^2] and specifically this implementation follows the method proposed by Anderson[^1]
The algorithms runs a multiple times faster when using julia multi-threaded. 

Normally, the algorithm converges very fast within 4 to 8 iterations, but sometimes the algorithm becomes unstable which could lead in this implementation to a singular matrix execption. In that case, choosing different starting points for the parameters can help to find a stable solution.


[^1]:
	> Anderson, T. W. (1977). Estimation for autoregressive moving average models in the time and frequency domains. The Annals of Statistics, 5(5), 842-865.
	
[^2]:
	> Åström, K. J., & Torsten, B. (1965). Numerical identification of linear dynamic systems from normal operating records. IFAC Proceedings Volumes, 2(2), 96-111.


```@docs
armaNR
```

### State-Space ML

A so called Markovian representation is used to estimate an ARMA(p, q) model by maximum likelihood (ML). 
The ML function is derived by using the Kalman recursion as explained by Jones[^3] and allows also for missing observations.

The initial covariance matrix is calculated as proposed by Akaike[^4].

For optimization the optim.jl package is used and serveral methods - `:NelderMead`, `:LBFGS`, `:Box` - can be chosen. Most methods use the so called Jones reparametrization, except the box constrained method `:Box`, which restrains the parameter space between -1.0 and 1.0.

Two time series textbooks, one by Box, Jenkins et al.[^5] and the other by Fuller[^6], give a short and
concise explanation of the specific state-space representation used here.  

[^3]: 
	> Jones, R. H. (1980). Maximum likelihood fitting of ARMA models to time series with missing observations. Technometrics, 22(3), 389-395.
	
[^4]:
	> Akaike, H. (1978). Covariance matrix computation of the state variable of a stationary Gaussian process. In Selected Papers of Hirotugu Akaike (pp. 249-254). New York, NY: Springer New York.
	
[^5]: 
	> Box, G. E. P., Jenkins, G. M., & Reinsel, G. C. (2008). Time series analysis: Forecasting and control (4th ed.). John Wiley & Sons.

[^6]:
	>Fuller, W. A. (1996). Introduction to Statistical Time Series. -- 2nd ed. John Wiley & Sons

```@docs
armaJones
```

## Missing Observations

The function `armaJones` can handle missing observations as long as they are encoded as NaN in a generic `Vector{T}`. 
For now the method to get the initial parameters cannot handle missing observations, so a vector with
an inital estimator for the autoregressive parameters ``\phi`` have to be supplied in likewise manner: 
`armaJones(y_with_NaN, 2, q, ϕ=[0.1, 0.2])`


## Stationarity 

```@docs
arStationarity
```


## Infinite Moving Average

A stationary time series ``y_t`` as defined above can be alternatively written as an 
infinite moving average as 

```math
	y_{t} = \sum_{i=0}^{\infty} \psi_{i} \epsilon_{t-i},
```

where generally ``\psi_{0}`` is defined as ``1``. 
`calPsi` calculates the first i=1 to i=maxLag parameters ``\psi_{i}`` (excluding ``\psi_{0}``),
given the parameter vectors ``\phi`` and ``\theta``.

```@docs
calPsi
```

## Invertibility 

```@docs
maInvertibility
```

```@docs
maInvertible
```

### Inverted Form

An ARMA process ``y_t`` as defined above can be alternatively written as an 
infinite autoregressive process as 

```math
	y_{t} = \sum_{i=1}^{\infty} \pi_{i} y_{t-i} + \epsilon_{t},
```

as long as the MA coefficients meet the condition of invertibility (see above). 
`calPi` calculates the first i=1 to i=maxLag parameters ``\pi_{i}``,
given the parameter vectors ``\phi`` and ``\theta``.



```@docs
calPi
```

## Forecasting

```@docs
armaForecast
```

```@docs
maForecast
```

```@docs
arForecast
```
