abstract type CohesionFunction end

# ! no coesione
struct NoCohesionFunction1_T1 <: CohesionFunction

    

    function NoCohesionFunction1_T1()

        new()

    end

end

function create_same_object(obj::NoCohesionFunction1_T1)

    return NoCohesionFunction1_T1()

end




# ! DP 
struct CohesionFunctionDP_T2 <: CohesionFunction

    alpha::Vector{Float64}
    do_samp::Bool
    
    function CohesionFunctionDP_T2(alpha::Vector{Float64}, do_samp::Bool)

        new(alpha, do_samp)

    end

end



function CohesionFunctionDP_T2(; parameter::Float64, do_samp::Bool=false)

    CohesionFunctionDP_T2([parameter], do_samp)

end

function create_same_object(obj::CohesionFunctionDP_T2)

    return CohesionFunctionDP_T2(parameter=obj.alpha[1], do_samp=obj.do_samp)

end



# ! Nobs
struct CohesionFunctionNobs_T2 <: CohesionFunction

    alpha::Vector{Float64}
    do_samp::Bool
    
    function CohesionFunctionNobs_T2(alpha::Vector{Float64}, do_samp::Bool)

        new(alpha, do_samp)

    end

end



function CohesionFunctionNobs_T2(; parameter::Float64, do_samp::Bool=false)

    CohesionFunctionNobs_T2([parameter], do_samp)

end

function create_same_object(obj::CohesionFunctionNobs_T2)

    return CohesionFunctionNobs_T2(parameter=obj.alpha[1], do_samp=obj.do_samp)

end





 
# ! compute
function compute_cohesion(; obj_cohesion::CF, obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5, obj_data::TD)::Float64 where {TD<:GeneralData,CF<:CohesionFunction}

    return compute_cohesion_app(obj_cohesion , obj_graph , obj_mixture , obj_data )

end
function compute_cohesion_app(obj_cohesion::NoCohesionFunction1_T1, obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5, obj_data::TD)::Float64 where {TD<:GeneralData}

    return 0.0

end
function compute_cohesion_app(obj_cohesion::CohesionFunctionDP_T2, obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5, obj_data::TD)::Float64 where {TD<:GeneralData}

    #clust_n = countmap(obj_mixture.cluster)
    #println("clust_n=", clust_n)
    log_ret::Float64 = 0.0
    log_alpha::Float64 = log(obj_cohesion.alpha[1])
    for k in 1:obj_mixture.K[1]
        @assert obj_data.n_which_obs[k] > 0
        log_ret += log_alpha + 1.0*logfactorial(obj_data.n_which_obs[k] -1)
    end

    #if length(clust_n) < obj_mixture.Kmax
    #    for k in (length(clust_n)+1):obj_mixture.Kmax
    #        log_ret += log_alpha
    #    end
    #end
        
#println("log_ret=",log_ret)
    #println("log_ret=",log_ret)
    return log_ret
end


function compute_cohesion_app(obj_cohesion::CohesionFunctionNobs_T2, obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5, obj_data::TD)::Float64 where {TD<:GeneralData}

    #clust_n = countmap(obj_mixture.cluster)
    #println("clust_n=", clust_n)
    log_ret::Float64 = 1.0
    
    for k in 1:obj_mixture.K[1]
        @assert obj_data.n_which_obs[k] > 0
        if (1.0*obj_data.n_which_obs[k]) <= obj_cohesion.alpha[1]
            log_ret = -Inf
        end
        
    end
    
    return log_ret
end


#function compute_cohesion(; obj_cohesion::NoCohesionFunction1_T1, obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5, obj_data::TD)::Float64 where {TD<:GeneralData}


#    return 0.0
#end


# ! sampel hyperparameters

#function sample_cohesion_par(; obj_cohesion::CF, obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5, obj_data::TD, obj_prior::PriorsMod1_V7) where {TD<:GeneralData,CF<:CohesionFunction}

#    sample_cohesion_par_app(obj_cohesion, obj_graph, obj_mixture, obj_data, obj_prior)

#end

function sample_cohesion_par(obj_cohesion::CohesionFunctionNobs_T2, obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5, obj_data::TD, obj_prior::PriorsMod1_V7) where {TD<:GeneralData}

     

end

function sample_cohesion_par(obj_cohesion::NoCohesionFunction1_T1, obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5, obj_data::TD, obj_prior::PriorsMod1_V7) where {TD<:GeneralData}

     

end

function sample_cohesion_par(obj_cohesion::CohesionFunctionDP_T2, obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5, obj_data::TD, obj_prior::PriorsMod1_V7) where {TD<:GeneralData}

    if obj_cohesion.do_samp == true
        prior = obj_prior.alpha
        n::Int64 = obj_data.n_points
        n_clust::Int64 = obj_mixture.K[1]
        # Step 1: sample auxiliary variable
        psi::Float64 = rand(Beta(obj_cohesion.alpha[1] + 1, n))

        # Step 2: compute mixture weight
        pi_psi::Float64 = (params(prior)[1] + n_clust - 1.0) / (n * (params(prior)[2] - log(psi)) + params(prior)[1] + n_clust - 1.0)

        # Step 3: sample new eta
        if (rand(Uniform(0.0, 1.0)) < pi_psi)
            obj_cohesion.alpha[1] = rand(Gamma(params(prior)[1] + n_clust, 1.0 / (params(prior)[2] - log(psi))))
        else
            obj_cohesion.alpha[1] = rand(Gamma(params(prior)[1] + n_clust - 1.0, 1.0 / (params(prior)[2] - log(psi))))

        end
    end
    
    #println(obj_cohesion.alpha[1])

    
end




