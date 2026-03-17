
function sampling_all_parameters_conditional_to_gp(
    iterations::Int64,
    obj_graph_mcmc::GraphCluter_Vers8,
    obj_graph_prop::GraphCluter_Vers8,
    obj_mixture_mcmc::TestMixture_V5,
    obj_mixture_prop::TestMixture_V5,
    obj_data_mcmc::IndData_V1,
    obj_data_prop::IndData_V1,
    obj_prior::PriorsMod1_V7,
    adaptive_mcmc::Vector{MultiType1_V3},
    amcmc_phi::Vector{UniType1_V5},
    amcmc_sigma2::Vector{UniType1_V5}, 
    amcmc_tau2::Vector{UniType1_V5} 
)

    sampling_all_parameters_marginal_to_gp(
        iterations::Int64,
        obj_graph_mcmc::GraphCluter_Vers8,
        obj_graph_prop::GraphCluter_Vers8,
        obj_mixture_mcmc::TestMixture_V5,
        obj_mixture_prop::TestMixture_V5,
        obj_data_mcmc::IndData_V1,
        obj_data_prop::IndData_V1,
        obj_prior::PriorsMod1_V7,
        adaptive_mcmc::Vector{MultiType1_V3},
        amcmc_phi::Vector{UniType1_V5},
        amcmc_tau2::Vector{UniType1_V5}
    )

end



function sampling_all_parameters_marginal_to_gp(
    iterations::Int64,
    obj_graph_mcmc::GraphCluter_Vers8,
    obj_graph_prop::GraphCluter_Vers8,
    obj_mixture_mcmc::TestMixture_V5,
    obj_mixture_prop::TestMixture_V5,
    obj_data_mcmc::IndData_V1,
    obj_data_prop::IndData_V1,
    obj_prior::PriorsMod1_V7,
    adaptive_mcmc::Vector{MultiType1_V3},
    amcmc_phi::Vector{UniType1_V5},
    amcmc_tau2::Vector{UniType1_V5}
)


    ## ! tau2
    K::Int64 = obj_mixture_mcmc.Kmax[1]

    a_par::Vector{Float64} = ones(Float64, K) .* params(obj_prior.tau2)[1]
    b_par::Vector{Float64} = ones(Float64, K) .* params(obj_prior.tau2)[2]
    n_points::Int64 = size(obj_data_mcmc.obs, 1)
    
    for i = 1:n_points
        k = obj_mixture_mcmc.cluster[i]
        a_par[k] += 0.5
        b_par[k] += 0.5 * (obj_data_mcmc.obs[i] - obj_data_mcmc.mu[k])^2
    end

    for k = 1:K
        
        tau2_prop = rand(Normal(obj_data_mcmc.tau2[k], amcmc_tau2[k].sd[1]))
        mh_ratio = -Inf
        if (tau2_prop > params(obj_prior.tau2)[3]) && (tau2_prop < params(obj_prior.tau2)[4])
        
            mh_ratio = logpdf(InverseGamma( a_par[k], b_par[k]), tau2_prop) - logpdf(InverseGamma(a_par[k], b_par[k]), obj_data_mcmc.tau2[k]) 

        end
        if rand(Uniform(0.0, 1.0)) < exp(mh_ratio)
            obj_data_mcmc.tau2[k] = tau2_prop  
        else
            
        end
        obj_data_prop.tau2[k] = obj_data_mcmc.tau2[k]
        update_amcmc(amcmc_tau2[k], iterations, true, min(1.0,exp(mh_ratio)))
        
        
    end

    ## !  mu
    mean_mu::Vector{Float64} = ones(Float64, K) .* (params(obj_prior.mu)[1] / (params(obj_prior.mu)[2])^2.0)
    var_mu::Vector{Float64} = ones(Float64, K)  .* (1.0/ (params(obj_prior.mu)[2])^2.0)
    for i = 1:n_points
        k = obj_mixture_mcmc.cluster[i]
        var_mu[k] += 1.0/obj_data_mcmc.tau2[k]
        mean_mu[k] += obj_data_mcmc.obs[i] / obj_data_mcmc.tau2[k]
    end

    for k = 1:K

        var_mu[k] =  1.0 / var_mu[k]
        #println(sum(obj_data_mcmc.inv_sigma_mat[k],dims=1) * obj_data_mcmc.gp[:,k] )
        mean_mu[k] = mean_mu[k] * var_mu[k]
        obj_data_mcmc.mu[k] = rand(Truncated( Normal(mean_mu[k], sqrt(var_mu[k])), params(obj_prior.mu)[3], params(obj_prior.mu)[4]))
        obj_data_prop.mu[k] = obj_data_mcmc.mu[k]

    end

  
    for k = 1:obj_mixture_mcmc.Kmax[1]
        update_which(obj_data_prop, obj_mixture_prop, k)
        update_likelihood_marginal_to_GP(obj_data_prop, obj_mixture_prop, k)

        update_which(obj_data_mcmc, obj_mixture_mcmc, k)
        update_likelihood_marginal_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
    end



end



function sampling_all_parameters_marginal_to_gp(
    iterations::Int64,
    obj_graph_mcmc::GraphCluter_Vers8,
    obj_graph_prop::GraphCluter_Vers8,
    obj_mixture_mcmc::TestMixture_V5,
    obj_mixture_prop::TestMixture_V5,
    obj_data_mcmc::GpDataMarginalized_Vers9,
    obj_data_prop::GpDataMarginalized_Vers9,
    obj_prior::PriorsMod1_V7,
    adaptive_mcmc::Vector{MultiType1_V3},
    amcmc_phi::Vector{UniType1_V5},
    amcmc_tau2::Vector{UniType1_V5}
)


    sd_vector::Vector{Float64} = [0.0001, 0.001, 0.01, 0.5]
    MH_ratio::Float64 = 0.0
    do_samp::Bool = true
    accept::Bool = false
    for k = 1:obj_mixture_mcmc.Kmax

        adaptive_mcmc[k].par_acc[1] = obj_data_mcmc.sigma2[k]
        adaptive_mcmc[k].par_acc[2] = obj_data_mcmc.tau2[k]
        adaptive_mcmc[k].par_acc[3] = obj_data_mcmc.rho[k]
        adaptive_mcmc[k].par_acc[4] = obj_data_mcmc.mu[k]

        sample_amcmc(adaptive_mcmc[k])

        obj_data_prop.sigma2[k] = adaptive_mcmc[k].par_prop[1]
        obj_data_prop.tau2[k] = adaptive_mcmc[k].par_prop[2]
        obj_data_prop.rho[k] = adaptive_mcmc[k].par_prop[3]
        obj_data_prop.mu[k] = adaptive_mcmc[k].par_prop[4]

        do_samp = true
        MH_ratio = 0.0
        if (obj_data_prop.sigma2[k] < params(obj_prior.sigma2)[3]) ||
           (obj_data_prop.sigma2[k] > params(obj_prior.sigma2)[4])
            do_samp = false

        end

        if (obj_data_prop.rho[k] < params(obj_prior.rho)[1]) ||
           (obj_data_prop.rho[k] > params(obj_prior.rho)[2])
            do_samp = false

        end

        if (obj_data_prop.tau2[k] < params(obj_prior.tau2)[3]) ||
           (obj_data_prop.tau2[k] > params(obj_prior.tau2)[4])
            do_samp = false

        end

        if (obj_data_prop.mu[k] < params(obj_prior.mu)[3]) ||
           (obj_data_prop.mu[k] > params(obj_prior.mu)[4])
            do_samp = false

        end

        if do_samp == false

            MH_ratio = -Inf

        else

            MH_ratio = logpdf(obj_prior.sigma2, obj_data_prop.sigma2[k]) -
                logpdf(obj_prior.sigma2, obj_data_mcmc.sigma2[k]) +
                logpdf(obj_prior.rho, obj_data_prop.rho[k]) -
                logpdf(obj_prior.rho, obj_data_mcmc.rho[k]) +
                logpdf(obj_prior.tau2, obj_data_prop.tau2[k]) -
                logpdf(obj_prior.tau2, obj_data_mcmc.tau2[k]) +
                logpdf(obj_prior.mu, obj_data_prop.mu[k]) -
                logpdf(obj_prior.mu, obj_data_mcmc.mu[k])

            if k <= obj_mixture_mcmc.K[1]

                to_marginal_model_k(iterations, obj_graph_mcmc, obj_mixture_mcmc, obj_data_prop, obj_prior, k)
                MH_ratio += obj_data_prop.log_likelihood[k] - obj_data_mcmc.log_likelihood[k]

            end





        end
        #println(MH_ratio)
        if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)

            copy_from_to(obj_data_prop, obj_data_mcmc, k)
            adaptive_mcmc[k].par_acc .= adaptive_mcmc[k].par_prop
            accept = true
        else

            copy_from_to(obj_data_mcmc, obj_data_prop, k)
            accept = false
        end

        update_amcmc(adaptive_mcmc[k], iterations, accept, min(exp(MH_ratio), 1.0))




    end




end





function sampling_all_parameters_marginal_to_gp(
    iterations::Int64,
    obj_graph_mcmc::GraphCluter_Vers8,
    obj_graph_prop::GraphCluter_Vers8,
    obj_mixture_mcmc::TestMixture_V5,
    obj_mixture_prop::TestMixture_V5,
    obj_data_mcmc::LEROUXnoNugget_Vers6,
    obj_data_prop::LEROUXnoNugget_Vers6,
    obj_prior::PriorsMod1_V7,
    adaptive_mcmc::Vector{MultiType1_V3},
    amcmc_phi::Vector{UniType1_V5},
    amcmc_tau2::Vector{UniType1_V5}
)


    sd_vector::Vector{Float64} = [0.0001, 0.001, 0.01, 0.5]
    MH_ratio::Float64 = 0.0
    do_samp::Bool = true
    accept::Bool = false
    for k = 1:obj_mixture_mcmc.Kmax

        #adaptive_mcmc[k].par_acc[1] = obj_data_mcmc.sigma2[k]
        adaptive_mcmc[k].par_acc[1] = obj_data_mcmc.tau2[k]
        adaptive_mcmc[k].par_acc[2] = obj_data_mcmc.rho[k]
        adaptive_mcmc[k].par_acc[3] = obj_data_mcmc.mu[k]

        sample_amcmc(adaptive_mcmc[k])

        #obj_data_prop.sigma2[k] = adaptive_mcmc[k].par_prop[1]
        obj_data_prop.tau2[k] = adaptive_mcmc[k].par_prop[1]
        obj_data_prop.rho[k] = adaptive_mcmc[k].par_prop[2]
        obj_data_prop.mu[k] = adaptive_mcmc[k].par_prop[3]

        do_samp = true
        MH_ratio = 0.0
        #if (obj_data_prop.sigma2[k] < params(obj_prior.sigma2)[3]) ||
        #   (obj_data_prop.sigma2[k] > params(obj_prior.sigma2)[4])
        #    do_samp = false

        #end

        if (obj_data_prop.rho[k] < params(obj_prior.rho)[1]) ||
           (obj_data_prop.rho[k] > params(obj_prior.rho)[2])
            do_samp = false

        end

        if (obj_data_prop.tau2[k] < params(obj_prior.tau2)[3]) ||
           (obj_data_prop.tau2[k] > params(obj_prior.tau2)[4])
            do_samp = false

        end

        if (obj_data_prop.mu[k] < params(obj_prior.mu)[3]) ||
           (obj_data_prop.mu[k] > params(obj_prior.mu)[4])
            do_samp = false

        end

        if do_samp == false

            MH_ratio = -Inf

        else

            MH_ratio =logpdf(obj_prior.rho, obj_data_prop.rho[k]) -
                logpdf(obj_prior.rho, obj_data_mcmc.rho[k]) +
                logpdf(obj_prior.tau2, obj_data_prop.tau2[k]) -
                logpdf(obj_prior.tau2, obj_data_mcmc.tau2[k]) +
                logpdf(obj_prior.mu, obj_data_prop.mu[k]) -
                logpdf(obj_prior.mu, obj_data_mcmc.mu[k])

            if k <= obj_mixture_mcmc.K[1]

                to_marginal_model_k(iterations, obj_graph_mcmc, obj_mixture_mcmc, obj_data_prop, obj_prior, k)
                MH_ratio += obj_data_prop.log_likelihood[k] - obj_data_mcmc.log_likelihood[k]

            end





        end
        #println(MH_ratio)
        if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)

            copy_from_to(obj_data_prop, obj_data_mcmc, k)
            adaptive_mcmc[k].par_acc .= adaptive_mcmc[k].par_prop
            accept = true
        else

            copy_from_to(obj_data_mcmc, obj_data_prop, k)
            accept = false
        end

        update_amcmc(adaptive_mcmc[k], iterations, accept, min(exp(MH_ratio), 1.0))




    end




end




# NOTE: DA FINIRE
#function sampling_all_parameters_conditional_to_gp(
#    iterations::Int64,
#    obj_graph_mcmc::GraphCluter_Vers8,
#    obj_graph_prop::GraphCluter_Vers8,
#    obj_mixture_mcmc::TestMixture_V5,
#    obj_mixture_prop::TestMixture_V5,
#    obj_data_mcmc::GpDataMarginalized_Vers9,
#    obj_data_prop::GpDataMarginalized_Vers9,
#    obj_prior::PriorsMod1_V7,
#    adaptive_mcmc::Vector{MultiType1_V3},
#    amcmc_phi::Vector{UniType1_V5},
#    amcmc_tau2::Vector{UniType1_V5},
#    amcmc_sigma2::Vector{UniType1_V5}
#)


#    ## ! tau2
#    K::Int64 = obj_mixture_mcmc.Kmax[1]

#    a_par::Vector{Float64} = ones(Float64, K) .* params(obj_prior.tau2)[1]
#    b_par::Vector{Float64} = ones(Float64, K) .* params(obj_prior.tau2)[2]
#    n_points::Int64 = size(obj_data_mcmc.obs, 1)
    
#    for i = 1:n_points
#        k = obj_mixture_mcmc.cluster[i]
#        a_par[k] += 0.5
#        b_par[k] += 0.5 * (obj_data_mcmc.obs[i] - obj_data_mcmc.gp[i,k])^2
#    end

#    for k = 1:K
        
#        tau2_prop = rand(Normal(obj_data_mcmc.tau2[k], amcmc_tau2[k].sd[1]))
#        mh_ratio = -Inf
#        if (tau2_prop > params(obj_prior.tau2)[3]) && (tau2_prop < params(obj_prior.tau2)[4])
        
#            mh_ratio = logpdf(InverseGamma( a_par[k], b_par[k]), tau2_prop) - logpdf(InverseGamma(a_par[k], b_par[k]), obj_data_mcmc.tau2[k]) 

#        end
#        if rand(Uniform(0.0, 1.0)) < exp(mh_ratio)
#            obj_data_mcmc.tau2[k] = tau2_prop  
#        else
            
#        end
#        obj_data_prop.tau2[k] = obj_data_mcmc.tau2[k]
#        update_amcmc(amcmc_tau2[k], iterations, true, min(1.0,exp(mh_ratio)))
        
        
#    end
### !  mu
#    mean_mu::Float64 = 0.0
#    var_mu::Float64 = 0.0
#    for k = 1:obj_mixture_mcmc.K[1]

#        var_mu = 1.0 / (sum(obj_data_mcmc.inv_sigma_mat[k]) + 1.0 / (params(obj_prior.mu)[2])^2.0)
#        #println(sum(obj_data_mcmc.inv_sigma_mat[k],dims=1) * obj_data_mcmc.gp[:,k] )
#        mean_mu =
#            var_mu * (
#                (sum(obj_data_mcmc.inv_sigma_mat[k], dims = 1)*obj_data_mcmc.gp[:, k])[1] +
#                params(obj_prior.mu)[1] / (params(obj_prior.mu)[2])^2.0
#            )

#        obj_data_mcmc.mu[k] = rand(
#            Truncated(
#                Normal(mean_mu, sqrt(var_mu)),
#                params(obj_prior.mu)[3],
#                params(obj_prior.mu)[4],
#            ),
#        )
#        obj_data_prop.mu[k] = obj_data_mcmc.mu[k]

#    end

#    # ! sigma2
#    a_sigma::Float64 = 0.0
#    b_sigma::Float64 = 0.0
#    gp_mu::Vector{Float64} = zeros(Float64, n_points)
#    for k = 1:obj_mixture_mcmc.Kmax[1]
        

        

#        sigma_old = obj_data_mcmc.sigma2[k]
#        if k <= obj_mixture_mcmc.K[1]
#            gp_mu = obj_data_mcmc.gp[:, k] .- obj_data_mcmc.mu[k]
#            a_sigma = 0.5 * n_points + params(obj_prior.sigma2)[1]
#            b_sigma = 0.5 * ( transpose(gp_mu) * (sigma_old .* obj_data_mcmc.inv_sigma_mat[k]) * gp_mu) + params(obj_prior.sigma2)[2]
#        else
#            a_sigma = params(obj_prior.sigma2)[1]
#            b_sigma =  params(obj_prior.sigma2)[2]
#        end
        
        
#        sigma2_prop = rand(Normal(obj_data_mcmc.sigma2[k], amcmc_sigma2[k].sd[1]))
#        mh_ratio = -Inf
#        if (sigma2_prop > params(obj_prior.sigma2)[3]) && (sigma2_prop < params(obj_prior.sigma2)[4])
        
#            mh_ratio = logpdf(InverseGamma( a_sigma, b_sigma), sigma2_prop) - logpdf(InverseGamma(a_sigma, b_sigma), obj_data_mcmc.sigma2[k]) 

#        end
#        if rand(Uniform(0.0, 1.0)) < exp(mh_ratio)
#            obj_data_mcmc.sigma2[k] = sigma2_prop
            
#        else
            
#        end
#        obj_data_prop.sigma2[k] = obj_data_mcmc.sigma2[k]
#        update_amcmc(amcmc_sigma2[k], iterations, true, min(1.0,exp(exp(mh_ratio))))
            


#        #obj_data_mcmc.sigma2[k] = rand( Truncated( InverseGamma(a_sigma, b_sigma), params(obj_prior.sigma2)[3], params(obj_prior.sigma2)[4]))

        
        
        

#        obj_data_mcmc.inv_sigma_mat[k].data .=  obj_data_mcmc.inv_sigma_mat[k].data .* (sigma_old / obj_data_mcmc.sigma2[k])
#        obj_data_mcmc.sigma_mat[k].data .= obj_data_mcmc.sigma_mat[k].data .* (obj_data_mcmc.sigma2[k] / sigma_old)
#        obj_data_mcmc.log_det[k] = obj_data_mcmc.log_det[k] + n_points * log(obj_data_mcmc.sigma2[k]) - n_points * log(sigma_old)

#        obj_data_prop.sigma2[k] = obj_data_mcmc.sigma2[k]
#        obj_data_prop.inv_sigma_mat[k].data .= obj_data_mcmc.inv_sigma_mat[k].data
#        obj_data_prop.sigma_mat[k].data .= obj_data_mcmc.sigma_mat[k].data
#        obj_data_prop.log_det[k] = obj_data_mcmc.log_det[k]
#    end



#    #phi
#    mh_ratio::Float64 = 0.0
#    #println("Start")
#    for k = 1:obj_mixture_mcmc.K[1]
        
#        if obj_data_mcmc.n_which_obs[k] > 0
#            obj_data_prop.rho[k] = rand(Normal(obj_data_mcmc.rho[k], amcmc_phi[k].sd[1]))
#            mh_ratio = 0.0
#            if (obj_data_prop.rho[k] > params(obj_prior.rho)[1]) && (obj_data_prop.rho[k] < params(obj_prior.rho)[2])
                

#                obj_data_prop.sigma_mat[k].data .= Symmetric( temperature * obj_data_prop.sigma2[k] .* exp.(-obj_data_prop.rho[k] .* obj_data_prop.distance_mat))

#                chol_mat = cholesky(obj_data_prop.sigma_mat[k])
#                obj_data_prop.inv_sigma_mat[k].data .= Symmetric(inv(chol_mat))


#                obj_data_prop.log_det[k] = 0
#                for i = 1:size(chol_mat.L.data, 1)
#                    obj_data_prop.log_det[k] += 2.0 * log(chol_mat.L.data[i, i])
#                end




#                gp_mu = obj_data_mcmc.gp[:, k] .- obj_data_mcmc.mu[k]

#                mh_ratio += -0.5 * obj_data_prop.log_det[k] - 0.5 * transpose(gp_mu) * obj_data_prop.inv_sigma_mat[k] * gp_mu - ( -0.5 * obj_data_mcmc.log_det[k] -  0.5 * transpose(gp_mu) * obj_data_mcmc.inv_sigma_mat[k] * gp_mu )
                
#            else
            
#                mh_ratio = -Inf
#            end
        
#            if rand(Uniform(0.0, 1.0)) < exp(mh_ratio)

#                copy_from_to(obj_data_prop, obj_data_mcmc, k)

#            else
#                copy_from_to(obj_data_mcmc, obj_data_prop, k)

#            end

#            update_amcmc(amcmc_phi[k], iterations, true, min(1.0, exp(mh_ratio)))

#        else

#            obj_data_mcmc.rho[k] = rand(Uniform(params(obj_prior.rho)[1], params(obj_prior.rho)[2]))

#            update_amcmc(amcmc_phi[k], iterations, true, amcmc_phi[k].target_alpha)


#            copy_from_to(obj_data_mcmc, obj_data_prop, k)
#        end



#    end
#    if obj_mixture_mcmc.K[1] < obj_mixture_mcmc.Kmax[1]

#        for k = (obj_mixture_mcmc.K[1]+1):obj_mixture_mcmc.Kmax[1]

#            obj_data_mcmc.rho[k] = rand(obj_prior.rho)
#            update_amcmc(amcmc_phi[k], iterations, true, amcmc_phi[k].target_alpha)

#            obj_data_mcmc.mu[k] = rand(obj_prior.mu)
#            obj_data_mcmc.sigma2[k] = rand(obj_prior.sigma2)

#            copy_from_to(obj_data_mcmc, obj_data_prop, k)
#        end

#    end
#    #

#    for k = 1:obj_mixture_mcmc.Kmax[1]
#        update_which(obj_data_prop, obj_mixture_prop, k)
#        update_param_cluster_conditional(obj_data_prop, obj_mixture_prop, k, temperature)

#        update_which(obj_data_mcmc, obj_mixture_mcmc, k)
#        update_param_cluster_conditional(obj_data_mcmc, obj_mixture_mcmc, k, temperature)

#    end

#    ### !  mu
#    #mean_mu::Vector{Float64} = ones(Float64, K) .* (params(obj_prior.mu)[1] / (params(obj_prior.mu)[2])^2.0)
#    #var_mu::Vector{Float64} = ones(Float64, K)  .* (1.0/ (params(obj_prior.mu)[2])^2.0)
#    #for i = 1:n_points
#    #    k = obj_mixture_mcmc.cluster[i]
#    #    var_mu[k] += 1.0/obj_data_mcmc.tau2[k]
#    #    mean_mu[k] += obj_data_mcmc.obs[i] / obj_data_mcmc.tau2[k]
#    #end

#    #for k = 1:K

#    #    var_mu[k] =  1.0 / var_mu[k]
#    #    #println(sum(obj_data_mcmc.inv_sigma_mat[k],dims=1) * obj_data_mcmc.gp[:,k] )
#    #    mean_mu[k] = mean_mu[k] * var_mu[k]
#    #    obj_data_mcmc.mu[k] = rand(Truncated( Normal(mean_mu[k], sqrt(var_mu[k])), params(obj_prior.mu)[3], params(obj_prior.mu)[4]))
#    #    obj_data_prop.mu[k] = obj_data_mcmc.mu[k]

#    #end

  
#    #for k = 1:obj_mixture_mcmc.Kmax[1]
#    #    update_which(obj_data_prop, obj_mixture_prop, k)
#    #    update_likelihood_marginal_to_GP(obj_data_prop, obj_mixture_prop, k)

#    #    update_which(obj_data_mcmc, obj_mixture_mcmc, k)
#    #    update_likelihood_marginal_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
#    #end



#end


#function sampling_all_parameters_full(
#    iterations::Int64,
#    obj_graph_mcmc::GraphCluter_Vers8,
#    obj_graph_prop::GraphCluter_Vers8,
#    obj_mixture_mcmc::TestMixture_V5,
#    obj_mixture_prop::TestMixture_V5,
#    obj_data_mcmc::GpDataMarginalized_Vers9,
#    obj_data_prop::GpDataMarginalized_Vers9,
#    obj_prior::PriorsMod1_V7,
#    temperature::Float64,
#    adaptive_mcmc::Vector{MultiType1_V3},
#    amcmc_phi::Vector{UniType1_V5},
#    amcmc_sigma2::Vector{UniType1_V5}, 
#    amcmc_tau2::Vector{UniType1_V5} 
#)



#    ## ! tau2
#    K::Int64 = obj_mixture_mcmc.Kmax[1]
#    for k = 1:obj_mixture_mcmc.Kmax[1]
#        update_which(obj_data_prop, obj_mixture_prop, k)
#        update_param_cluster_conditional(obj_data_prop, obj_mixture_prop, k, temperature)

#        update_which(obj_data_mcmc, obj_mixture_mcmc, k)
#        update_param_cluster_conditional(obj_data_mcmc, obj_mixture_mcmc, k, temperature)

#    end


#    a_par::Vector{Float64} = ones(Float64, K) .* params(obj_prior.tau2)[1]
#    b_par::Vector{Float64} = ones(Float64, K) .* params(obj_prior.tau2)[2]
#    n_points::Int64 = size(obj_data_mcmc.obs, 1)
    
#    for i = 1:n_points
#        k = obj_mixture_mcmc.cluster[i]
#        a_par[k] += 0.5
#        b_par[k] += 0.5 * (obj_data_mcmc.obs[i] - obj_data_mcmc.gp[i, k])^2
#    end

#    for k = 1:K
        
#        tau2_prop = rand(Normal(obj_data_mcmc.tau2[k], amcmc_tau2[k].sd[1]))
#        mh_ratio = -Inf
#        if (tau2_prop > params(obj_prior.tau2)[3]) && (tau2_prop < params(obj_prior.tau2)[4])
        
#            mh_ratio = logpdf(InverseGamma( a_par[k], b_par[k]), tau2_prop) - logpdf(InverseGamma(a_par[k], b_par[k]), obj_data_mcmc.tau2[k]) 

#        end
#        if rand(Uniform(0.0, 1.0)) < exp(mh_ratio)
#            obj_data_mcmc.tau2[k] = tau2_prop
            
#        else
            
#        end
#        obj_data_prop.tau2[k] = obj_data_mcmc.tau2[k]
#        update_amcmc(amcmc_tau2[k], iterations, true, min(1.0,exp(mh_ratio)))
        
#        #obj_data_mcmc.tau2[k] = 1.0/rand(Truncated(Gamma(a_par[k],  1.0/b_par[k]  ), 1.0/params(obj_prior.tau2)[4], 1.0/params(obj_prior.tau2)[3]))
#        #obj_data_prop.tau2[k] = obj_data_mcmc.tau2[k]
        
#    end

#    ## !  mu
#    mean_mu::Float64 = 0.0
#    var_mu::Float64 = 0.0
#    for k = 1:obj_mixture_mcmc.K[1]

#        var_mu = 1.0 / (sum(obj_data_mcmc.inv_sigma_mat[k]) + 1.0 / (params(obj_prior.mu)[2])^2.0)
#        #println(sum(obj_data_mcmc.inv_sigma_mat[k],dims=1) * obj_data_mcmc.gp[:,k] )
#        mean_mu =
#            var_mu * (
#                (sum(obj_data_mcmc.inv_sigma_mat[k], dims = 1)*obj_data_mcmc.gp[:, k])[1] +
#                params(obj_prior.mu)[1] / (params(obj_prior.mu)[2])^2.0
#            )

#        obj_data_mcmc.mu[k] = rand(
#            Truncated(
#                Normal(mean_mu, sqrt(var_mu)),
#                params(obj_prior.mu)[3],
#                params(obj_prior.mu)[4],
#            ),
#        )
#        obj_data_prop.mu[k] = obj_data_mcmc.mu[k]

#    end

#    # ! sigma2
#    a_sigma::Float64 = 0.0
#    b_sigma::Float64 = 0.0
#    gp_mu::Vector{Float64} = zeros(Float64, n_points)
#    for k = 1:obj_mixture_mcmc.Kmax[1]
        

        

#        sigma_old = obj_data_mcmc.sigma2[k]
#        if k <= obj_mixture_mcmc.K[1]
#            gp_mu = obj_data_mcmc.gp[:, k] .- obj_data_mcmc.mu[k]
#            a_sigma = 0.5 * n_points + params(obj_prior.sigma2)[1]
#            b_sigma = 0.5 * ( transpose(gp_mu) * (sigma_old .* obj_data_mcmc.inv_sigma_mat[k]) * gp_mu) + params(obj_prior.sigma2)[2]
#        else
#            a_sigma = params(obj_prior.sigma2)[1]
#            b_sigma =  params(obj_prior.sigma2)[2]
#        end
        
        
#        sigma2_prop = rand(Normal(obj_data_mcmc.sigma2[k], amcmc_sigma2[k].sd[1]))
#        mh_ratio = -Inf
#        if (sigma2_prop > params(obj_prior.sigma2)[3]) && (sigma2_prop < params(obj_prior.sigma2)[4])
        
#            mh_ratio = logpdf(InverseGamma( a_sigma, b_sigma), sigma2_prop) - logpdf(InverseGamma(a_sigma, b_sigma), obj_data_mcmc.sigma2[k]) 

#        end
#        if rand(Uniform(0.0, 1.0)) < exp(mh_ratio)
#            obj_data_mcmc.sigma2[k] = sigma2_prop
            
#        else
            
#        end
#        obj_data_prop.sigma2[k] = obj_data_mcmc.sigma2[k]
#        update_amcmc(amcmc_sigma2[k], iterations, true, min(1.0,exp(exp(mh_ratio))))
            


#        #obj_data_mcmc.sigma2[k] = rand( Truncated( InverseGamma(a_sigma, b_sigma), params(obj_prior.sigma2)[3], params(obj_prior.sigma2)[4]))

        
        
        

#        obj_data_mcmc.inv_sigma_mat[k].data .=  obj_data_mcmc.inv_sigma_mat[k].data .* (sigma_old / obj_data_mcmc.sigma2[k])
#        obj_data_mcmc.sigma_mat[k].data .= obj_data_mcmc.sigma_mat[k].data .* (obj_data_mcmc.sigma2[k] / sigma_old)
#        obj_data_mcmc.log_det[k] = obj_data_mcmc.log_det[k] + n_points * log(obj_data_mcmc.sigma2[k]) - n_points * log(sigma_old)

#        obj_data_prop.sigma2[k] = obj_data_mcmc.sigma2[k]
#        obj_data_prop.inv_sigma_mat[k].data .= obj_data_mcmc.inv_sigma_mat[k].data
#        obj_data_prop.sigma_mat[k].data .= obj_data_mcmc.sigma_mat[k].data
#        obj_data_prop.log_det[k] = obj_data_mcmc.log_det[k]
#    end



#    #phi
#    mh_ratio::Float64 = 0.0
#    #println("Start")
#    for k = 1:obj_mixture_mcmc.K[1]
        
#        if obj_data_mcmc.n_which_obs[k] > 0
#            obj_data_prop.rho[k] = rand(Normal(obj_data_mcmc.rho[k], amcmc_phi[k].sd[1]))
#            mh_ratio = 0.0
#            if (obj_data_prop.rho[k] > params(obj_prior.rho)[1]) && (obj_data_prop.rho[k] < params(obj_prior.rho)[2])
                

#                obj_data_prop.sigma_mat[k].data .= Symmetric( temperature * obj_data_prop.sigma2[k] .* exp.(-obj_data_prop.rho[k] .* obj_data_prop.distance_mat))

#                chol_mat = cholesky(obj_data_prop.sigma_mat[k])
#                obj_data_prop.inv_sigma_mat[k].data .= Symmetric(inv(chol_mat))


#                obj_data_prop.log_det[k] = 0
#                for i = 1:size(chol_mat.L.data, 1)
#                    obj_data_prop.log_det[k] += 2.0 * log(chol_mat.L.data[i, i])
#                end




#                gp_mu = obj_data_mcmc.gp[:, k] .- obj_data_mcmc.mu[k]

#                mh_ratio += -0.5 * obj_data_prop.log_det[k] - 0.5 * transpose(gp_mu) * obj_data_prop.inv_sigma_mat[k] * gp_mu - ( -0.5 * obj_data_mcmc.log_det[k] -  0.5 * transpose(gp_mu) * obj_data_mcmc.inv_sigma_mat[k] * gp_mu )
                
#            else
            
#                mh_ratio = -Inf
#            end
        
#            if rand(Uniform(0.0, 1.0)) < exp(mh_ratio)

#                copy_from_to(obj_data_prop, obj_data_mcmc, k)

#            else
#                copy_from_to(obj_data_mcmc, obj_data_prop, k)

#            end

#            update_amcmc(amcmc_phi[k], iterations, true, min(1.0, exp(mh_ratio)))

#        else

#            obj_data_mcmc.rho[k] = rand(Uniform(params(obj_prior.rho)[1], params(obj_prior.rho)[2]))

#            update_amcmc(amcmc_phi[k], iterations, true, amcmc_phi[k].target_alpha)


#            copy_from_to(obj_data_mcmc, obj_data_prop, k)
#        end



#    end
#    if obj_mixture_mcmc.K[1] < obj_mixture_mcmc.Kmax[1]

#        for k = (obj_mixture_mcmc.K[1]+1):obj_mixture_mcmc.Kmax[1]

#            obj_data_mcmc.rho[k] = rand(obj_prior.rho)
#            update_amcmc(amcmc_phi[k], iterations, true, amcmc_phi[k].target_alpha)

#            obj_data_mcmc.mu[k] = rand(obj_prior.mu)
#            obj_data_mcmc.sigma2[k] = rand(obj_prior.sigma2)

#            copy_from_to(obj_data_mcmc, obj_data_prop, k)
#        end

#    end
#    #

#    for k = 1:obj_mixture_mcmc.Kmax[1]
#        update_which(obj_data_prop, obj_mixture_prop, k)
#        update_param_cluster_conditional(obj_data_prop, obj_mixture_prop, k, temperature)

#        update_which(obj_data_mcmc, obj_mixture_mcmc, k)
#        update_param_cluster_conditional(obj_data_mcmc, obj_mixture_mcmc, k, temperature)

#    end



#end






#function sampling_all_parameters(
#    iterations::Int64,
#    obj_graph_mcmc::GraphCluter_Vers8,
#    obj_graph_prop::GraphCluter_Vers8,
#    obj_mixture_mcmc::TestMixture_V5,
#    obj_mixture_prop::TestMixture_V5,
#    obj_data_mcmc::IndData_V1,
#    obj_data_prop::IndData_V1,
#    obj_prior::PriorsMod1_V7,
#    temperature::Float64,
#    adaptive_mcmc::Vector{MultiType1_V3},
#    amcmc_phi::Vector{UniType1_V5},
#)


#    sd_vector::Vector{Float64} = [0.0001, 0.001, 0.01, 0.5]
#    MH_ratio::Float64 = 0.0
#    do_samp::Bool = true
#    accept::Bool = false
#    for k = 1:obj_mixture_mcmc.Kmax


#        adaptive_mcmc[k].par_acc[1] = obj_data_mcmc.tau2[k]
#        adaptive_mcmc[k].par_acc[2] = obj_data_mcmc.mu[k]

#        sample_amcmc(adaptive_mcmc[k])


#        obj_data_prop.tau2[k] = adaptive_mcmc[k].par_prop[1]
#        obj_data_prop.mu[k] = adaptive_mcmc[k].par_prop[2]

#        do_samp = true
#        MH_ratio = 0.0



#        if (obj_data_prop.tau2[k] < params(obj_prior.tau2)[3]) ||
#           (obj_data_prop.tau2[k] > params(obj_prior.tau2)[4])
#            do_samp = false

#        end

#        if (obj_data_prop.mu[k] < params(obj_prior.mu)[3]) ||
#           (obj_data_prop.mu[k] > params(obj_prior.mu)[4])
#            do_samp = false

#        end

#        if do_samp == false

#            MH_ratio = -Inf

#        else

#            MH_ratio =
#                logpdf(obj_prior.tau2, obj_data_prop.tau2[k]) -
#                logpdf(obj_prior.tau2, obj_data_mcmc.tau2[k]) +
#                logpdf(obj_prior.mu, obj_data_prop.mu[k]) -
#                logpdf(obj_prior.mu, obj_data_mcmc.mu[k])

#            if k <= obj_mixture_mcmc.K[1]

#                update_param_cluster(obj_data_prop, obj_mixture_mcmc, k, temperature)
#                MH_ratio +=
#                    obj_data_prop.log_likelihood[k] - obj_data_mcmc.log_likelihood[k]

#            end





#        end
#        #println(MH_ratio)
#        if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)

#            copy_from_to(obj_data_prop, obj_data_mcmc, k)
#            adaptive_mcmc[k].par_acc .= adaptive_mcmc[k].par_prop
#            accept = true
#        else

#            copy_from_to(obj_data_mcmc, obj_data_prop, k)
#            accept = false
#        end

#        update_amcmc(adaptive_mcmc[k], iterations, accept, min(exp(MH_ratio), 1.0))




#    end




#end



