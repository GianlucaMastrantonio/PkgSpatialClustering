abstract type GeneralPriors end

struct PriorsMod1_V7 <: GeneralPriors

    
    mu::Truncated{Normal{Float64},Continuous,Float64,Float64,Float64}
    sigma2::Truncated{InverseGamma{Float64},Continuous,Float64,Float64,Float64}
    tau2::Truncated{InverseGamma{Float64},Continuous,Float64,Float64,Float64}
    rho::Uniform{Float64}
    prob::Beta{Float64}
    n_clust::Truncated{Geometric{Float64},Discrete,Float64,Float64,Float64}
    w::Normal{Float64}
    predictors::Normal{Float64}
    alpha::Gamma{Float64}



    function PriorsMod1_V7(
        mu::Truncated{Normal{Float64},Continuous,Float64,Float64,Float64},
        sigma2::Truncated{InverseGamma{Float64},Continuous,Float64,Float64,Float64},
        tau2::Truncated{InverseGamma{Float64},Continuous,Float64,Float64,Float64},
        rho::Uniform{Float64},
        prob::Beta{Float64},
        n_clust::Truncated{Geometric{Float64},Discrete,Float64,Float64,Float64},
        w::Normal{Float64},
        predictors::Normal{Float64},
        alpha::Gamma{Float64}
    )

        new(mu, sigma2, tau2, rho, prob, n_clust, w, predictors, alpha)

    end

end

function PriorsMod1_V7(;
    mu::Truncated{Normal{Float64},Continuous,Float64,Float64,Float64},
    sigma2::Truncated{InverseGamma{Float64},Continuous,Float64,Float64,Float64} = Truncated(InverseGamma(2.0, 1.0), 0.0, 15.0),
    tau2::Truncated{InverseGamma{Float64},Continuous,Float64,Float64,Float64},
    rho::Uniform{Float64} = Uniform(0.01, 0.99),
    prob::Beta{Float64},
    n_clust::Geometric{Float64},
    w::Normal{Float64},
    predictors::Normal{Float64},
    obj_mixture::TestMixture_V5,
    alpha::Gamma{Float64} = Gamma(1.0, 1.0)

)

    PriorsMod1_V7(mu, sigma2, tau2, rho, prob, Truncated(n_clust, 0, obj_mixture.Kmax - 1), w, predictors, alpha)

end

