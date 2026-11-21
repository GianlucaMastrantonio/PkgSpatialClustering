#function remove_and_compress(z::Vector{Int64}, j::Int64)::Vector{Int64}
#    c = z[j]                 # value to remove
#    znew = deleteat!(copy(z), j)

#    # decrease all values greater than c
#    for i in eachindex(znew)
#        if znew[i] > c
#            znew[i] -= 1
#        end
#    end

#    return znew
#end



function compute_proposal_change_cluster_split_merge(;
	from_k::Int64,
	to_k::Int64,
	Kmax::Int64,
	nobs::Int64,
	obj_mixture_from::TestMixture_V5,
	obj_mixture_to::TestMixture_V5,
  index_to::Int64,
  obj_data_from::TD,
	obj_data_to::TD,

)::Float64 where {TD <: GeneralData}

	#prob_proposal::Float64 = 0.0
	#prob_which::Float64 = 0.0
	#prob_order::Float64 = 0.0
	#prob_node::Float64 = 0.0

	if from_k == 1
		prob_proposal = -log(1.0)



	elseif from_k == Kmax
		prob_proposal = -log(1.0)

	else

		prob_proposal = -log(2.0)


	end

	#return 0.0
	if to_k < from_k ## merge
		return prob_proposal - log(from_k-1) - log(2.0)
	else # split/birth to maggiore di from
		return prob_proposal - log(sum(obj_data_from.n_which_obs[1:from_k] .> 1)) - log(obj_data_from.n_which_obs[index_to])  # - log(2.0)
		#return prob_proposal -  log(sum(obj_data_from.n_which_obs[1:from_k] .> 1))  -  log(obj_data_from.n_which_obs[index_to]-1) 
	end


end
function split_and_merge(
	iterations::Int64,
	obj_graph_mcmc::GraphCluter_Vers8,
	obj_graph_prop::GraphCluter_Vers8,
	obj_mixture_mcmc::TestMixture_V5,
	obj_mixture_prop::TestMixture_V5,
	obj_data_mcmc::TD,
	obj_data_prop::TD,
	obj_prior::PriorsMod1_V7,
	obj_cohesion_mcmc::TC,
	obj_cohesion_prop::TC;
	do_marg::Bool = true,
	n_try_prob::Int64 = 100,
	n_try_n::Int64 = 20,
) where {TD <: GeneralData, TC <: CohesionFunction}


	copy_from_to(obj_mixture_mcmc, obj_mixture_prop)
	copy_from_to(obj_graph_mcmc, obj_graph_prop)
	for k in 1:obj_mixture_prop.Kmax
		copy_from_to(obj_data_mcmc, obj_data_prop, k)
	end
	for k in 1:obj_mixture_mcmc.Kmax
		copy_from_to(obj_data_mcmc, obj_data_prop, k)
	end
	#k_mcmc = obj_mixture_mcmc.K[1]
	Kmax = obj_mixture_mcmc.Kmax

	miss_edge_mcmc = obj_mixture_mcmc.miss_edge
	miss_edge_prop = obj_mixture_prop.miss_edge
	#sep_clust_mcmc = obj_mixture_mcmc.sep_clust
	#sep_clust_prop = obj_mixture_prop.sep_clust

	MH_ratio::Float64 = 0.0


	sd_vector::Vector{Float64} = [0.0001, 0.001, 0.01, 0.5, 1.0]

	do_accept::Bool = false
	n_clust::Int64 = obj_mixture_mcmc.K[1]
	n_clust_prop::Int64 = n_clust
	#log_prob_prop::Float64 = 0.0
	#log_prob_mcmc::Float64 = 0.0
	k_old1::Int64 = 0
	k_old2::Int64 = 0
  k_prop::Int64 = 0
  n_k_prop::Int64 = 0
  n_k_gev2::Int64 = 0
  sample_sep::Int64 = 0
	#prob_proposta_prop::Float64 = 0.0
	#prob_proposta_mcmc::Float64 = 0.0
	#prob_which_prop::Float64 = 0.0
	#prob_which_mcmc::Float64 = 0.0
	#prob_order_prop::Float64 = 0.0
	#prob_order_mcmc::Float64 = 0.0

	is_new::Bool = false
	best_perm::Vector{Int64} = zeros(Int64, Kmax)
	freq_table::Matrix{Int64} = zeros(Int64, Kmax, Kmax)
	for isim in 1:n_try_prob


		obj_mixture_prop.prob[1] =
			rand(Normal(obj_mixture_mcmc.prob[1], sample(sd_vector, 1)[1]))

		MH_ratio = 0.0
		if (obj_mixture_prop.prob[1] > 0.0) & (obj_mixture_prop.prob[1] < 1.0)

			MH_ratio +=
				(n_clust + params(obj_prior.prob)[1] - 2.0) *
				log(obj_mixture_prop.prob[1]) +
				params(obj_prior.prob)[2] * log(1.0 - obj_mixture_prop.prob[1]) -
				log(1.0 - obj_mixture_prop.prob[1]^Kmax)

			MH_ratio -=
				(n_clust + params(obj_prior.prob)[1] - 2.0) *
				log(obj_mixture_mcmc.prob[1]) +
				params(obj_prior.prob)[2] * log(1.0 - obj_mixture_mcmc.prob[1]) -
				log(1.0 - obj_mixture_mcmc.prob[1]^Kmax)

			if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)
				obj_mixture_mcmc.prob[1] = obj_mixture_prop.prob[1]
			else

			end

		end
		obj_mixture_prop.prob[1] = obj_mixture_mcmc.prob[1]
	end
	#println("prob", obj_mixture_mcmc.prob[1])
	for isim in 1:n_try_n
    #if isim > 6 
		#	error("stop aa")
		#end
		do_accept = false
		MH_ratio = 0.0

		if n_clust == 1
			n_clust_prop = sample(1:2, 1)[1]
		elseif n_clust == Kmax
			n_clust_prop = sample([Kmax, Kmax - 1], 1)[1]
		else
			n_clust_prop = sample([n_clust - 1, n_clust + 1], 1)[1]
			#if mod(iterations,20) == 0
			#	println("")
			#	println("")
			#	println(iterations, " iter")
			#	println("")
			#	println("")
			#	n_clust_prop  = n_clust - 1
			#end
			
			
		end
		#n_clust_prop = n_clust +1



		obj_mixture_prop.K[1] = n_clust_prop

		if n_clust_prop != n_clust
			MH_ratio = 0.0
			obj_mixture_prop.K[1] = n_clust_prop

			if n_clust_prop > n_clust # ! siamo in cluster aumentati

        k_prop = sample(1:n_clust,1)[1]
        n_k_prop = obj_data_mcmc.n_which_obs[k_prop]
        
        iter_while = 0
        while n_k_prop < 2
          k_prop = sample(1:n_clust,1)[1]
          n_k_prop = obj_data_mcmc.n_which_obs[k_prop]
          iter_while += 1
          if iter_while > 1000
            println("While troppo lungo")
						return nothing
          end
        end
        ### da rivedere
        app_n = sample(1:(n_k_prop-1), 1)[1]
        iter_counts = 0
        iter_index = 0
        stop_ind = false
        #println("ASAS ")
        #println([ app_n, k_prop, n_k_prop, n_clust_prop, n_clust])
        while (iter_index <10000) & (stop_ind == false)
          iter_index = iter_index + 1
          #println(iter_index)
          if (obj_mixture_mcmc.cluster[obj_graph_mcmc.graph_st[iter_index,1]] == k_prop) && (obj_mixture_mcmc.cluster[obj_graph_mcmc.graph_st[iter_index,2]] == k_prop)
            
            iter_counts = iter_counts +1
          #println("iter_counts ", iter_counts)
            if iter_counts == app_n
              miss_edge_prop[n_clust_prop-1, 1] = obj_graph_mcmc.graph_st[iter_index,1]
              miss_edge_prop[n_clust_prop-1, 2] = obj_graph_mcmc.graph_st[iter_index,2]
              stop_ind = true
            end

          end
        end
        #sample_sep = sample(findall((obj_mixture_mcmc.cluster[ obj_graph_mcmc.graph_st[:,1]] .== k_prop .& obj_mixture_mcmc.cluster[ obj_graph_mcmc.graph_st[:,2]] .== k_prop) .== 1 ),1)[1]
        #println("ZZZ")
        #println([  ])
        #miss_edge_prop[n_clust_prop-1, :] = obj_graph_mcmc.graph_st[sample_sep, :]

				it_worked_zeta = update_zeta(obj_mixture_prop, obj_graph_prop)
        if it_worked_zeta == false
          error("update zeta non ha funzionato")
        end

        t_count = counts(obj_mixture_mcmc.cluster, obj_mixture_prop.cluster)
        mapping_mat = Dict(i => i for i in 1:n_clust)
        #println("A0")
        #println("aaa=", t_count)
        #println(k_prop)
        #println(miss_edge_prop)
        #println(miss_edge_mcmc)
        #println(obj_mixture_mcmc.cluster[miss_edge_mcmc[1:(n_clust-1),1]])
        #println(obj_mixture_mcmc.cluster[miss_edge_mcmc[1:(n_clust-1),2]])

        #println(obj_mixture_prop.cluster[miss_edge_prop[1:(n_clust_prop-1),1]])
        #println(obj_mixture_prop.cluster[miss_edge_prop[1:(n_clust_prop-1),2]])
        for kk in 1:n_clust

          if kk != k_prop
              max_col = argmax(t_count[kk,:]) 
              @assert count(>(0), t_count[kk,:])  == 1
              mapping_mat[max_col] = kk
          else
            nz_cols = findall(!iszero, t_count[kk,:])
            @assert length(nz_cols) == 2 
        
            if rand(Uniform(0.0,1.0)) < 0.5
              mapping_mat[nz_cols[1]] = kk
              mapping_mat[nz_cols[2]] = n_clust_prop
            else
              mapping_mat[nz_cols[2]] = kk
              mapping_mat[nz_cols[1]] = n_clust_prop
            end
          end

        end

        obj_mixture_prop.cluster .= getindex.(Ref(mapping_mat), obj_mixture_prop.cluster)


				sampling_from_prior(
					iterations,
					n_clust_prop,
					obj_graph_mcmc,
					obj_graph_prop,
					obj_mixture_mcmc,
					obj_mixture_prop,
					obj_data_mcmc,
					obj_data_prop,
					obj_prior,
				)
	
				map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust)
				sample_only_w(obj_graph_prop, obj_mixture_prop)
				#  println([sort!(unique(obj_mixture_mcmc.cluster)), sort!(unique(obj_mixture_prop.cluster))])
				for k in 1:(n_clust_prop-1)
					update_which(obj_data_prop, obj_mixture_prop, k)
					#  update_which(obj_data_mcmc, obj_mixture_mcmc, k)
					if do_marg == true
						update_marginal_model_param_k(iterations, obj_graph_prop, obj_mixture_prop, obj_data_prop, k)
						update_likelihood_marginal_to_GP(obj_data_prop, 	obj_mixture_prop, k,)
						update_likelihood_marginal_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
					else
						update_likelihood_conditional_to_GP(obj_data_prop, obj_mixture_prop, k,)
						update_likelihood_conditional_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
					end


				end
				k = n_clust_prop
				update_which(obj_data_prop, obj_mixture_prop, k)
				if do_marg == true
					update_marginal_model_param_k(iterations, obj_graph_prop, obj_mixture_prop, obj_data_prop, k)
					update_likelihood_marginal_to_GP(obj_data_prop, obj_mixture_prop, k)
				else
					update_likelihood_conditional_to_GP(obj_data_prop, obj_mixture_prop, k)
				end

				
				for k in 1:n_clust
					MH_ratio +=
						obj_data_prop.log_likelihood[k] - obj_data_mcmc.log_likelihood[k]
				end
				MH_ratio += obj_data_prop.log_likelihood[n_clust_prop]
				MH_ratio +=
					compute_cohesion(
						obj_cohesion = obj_cohesion_mcmc,
						obj_graph = obj_graph_prop,
						obj_mixture = obj_mixture_prop,
						obj_data = obj_data_prop,
					) - compute_cohesion(
						obj_cohesion = obj_cohesion_mcmc,
						obj_graph = obj_graph_mcmc,
						obj_mixture = obj_mixture_mcmc,
						obj_data = obj_data_mcmc,
					)

				#  println([MH_ratio, (n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]), (n_clust - 1) * log(obj_mixture_mcmc.prob[1])])
				# priors
				#println("Piu", [MH_ratio, (n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]) - (n_clust - 1) * log(obj_mixture_mcmc.prob[1]), -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax=Kmax, nobs=obj_data_mcmc.n_points) + compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax=Kmax, nobs=obj_data_mcmc.n_points)])

				MH_ratio +=
					(n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]) -
					(n_clust - 1) * log(obj_mixture_mcmc.prob[1])

				# proposal # 
				MH_ratio += 
        -compute_proposal_change_cluster_split_merge(from_k = n_clust,	to_k = n_clust_prop, Kmax = Kmax, nobs = obj_data_mcmc.n_points, obj_mixture_from = obj_mixture_mcmc, obj_mixture_to = obj_mixture_prop, index_to = k_prop, obj_data_from = obj_data_mcmc, obj_data_to = obj_data_prop) + 
				compute_proposal_change_cluster_split_merge(from_k = n_clust_prop,	to_k = n_clust, Kmax = Kmax, nobs = obj_data_mcmc.n_points, obj_mixture_from = obj_mixture_prop, obj_mixture_to = obj_mixture_mcmc, index_to = k_prop, obj_data_from = obj_data_prop, obj_data_to = obj_data_mcmc)

  
				#println("A=", -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax = Kmax) +compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax = Kmax))


				#println([n_clust, n_clust_prop, MH_ratio, obj_mixture_mcmc.prob[1]])

				if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)
					do_accept = true
				else
					do_accept = false
				end


			end

			if n_clust_prop < n_clust # NOTE: cluster diminuiti
				MH_ratio = 0.0
				if n_clust_prop > 1
					select_remove = sample(1:(n_clust_prop-1), 1)[1]
					#println("select_remove", select_remove)
					k_old1 = obj_mixture_prop.cluster[miss_edge_prop[select_remove,1]]
          k_old2 = obj_mixture_prop.cluster[miss_edge_prop[select_remove,2]]
          for imiss in select_remove:(n_clust_prop-1)
						miss_edge_prop[imiss, :] = miss_edge_mcmc[imiss+1, :]
					end
        
				else

          k_old1 = 1
          k_old2 = 2

        end
        

        
        if rand(Uniform(0.0,1.0))<0.5
  
          #println("A1")
          mapping_mat = Dict(i => i for i in 1:n_clust)
          mapping_mat[k_old2] = k_old1
          #println(mapping_mat)
          obj_mixture_prop.cluster .= getindex.(Ref(mapping_mat), obj_mixture_prop.cluster)
          map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust_prop)

          mapping_mat = Dict(zip( sort!(unique(obj_mixture_prop.cluster)), collect(1:n_clust_prop)))
          #println(mapping_mat)
          obj_mixture_prop.cluster .= getindex.(Ref(mapping_mat), obj_mixture_prop.cluster)
          map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust_prop)
          ## adesso sposto i parametri nellos tesso modo
          move_to_minus1_parameters_cluster(obj_data_prop, obj_mixture_prop, k_old2)
          k_prop = k_old2
        #println([k_old1, k_old2])
          #println(counts(obj_mixture_prop.cluster, obj_mixture_mcmc.cluster))
        else
        #println("A2")
          mapping_mat = Dict(i => i for i in 1:n_clust)
          mapping_mat[k_old1] = k_old2
          #println(mapping_mat)

          obj_mixture_prop.cluster .= getindex.(Ref(mapping_mat), obj_mixture_prop.cluster)
          map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust_prop)
          mapping_mat = Dict(zip( sort!(unique(obj_mixture_prop.cluster)), collect(1:n_clust_prop)))
          #println(mapping_mat)
          obj_mixture_prop.cluster .= getindex.(Ref(mapping_mat), obj_mixture_prop.cluster)
          map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust_prop)

          ## adesso sposto i parametri nellos tesso modo
          move_to_minus1_parameters_cluster(obj_data_prop, obj_mixture_prop, k_old1)
          k_prop = k_old1
          #println([k_old1, k_old2])
          #println(counts(obj_mixture_prop.cluster, obj_mixture_mcmc.cluster))
        end

				sample_only_w(obj_graph_prop, obj_mixture_prop)
			
				#    println([sort!(unique(obj_mixture_mcmc.cluster)), sort!(unique(obj_mixture_prop.cluster))])

				for k in 1:n_clust_prop
					update_which(obj_data_prop, obj_mixture_prop, k)


					if do_marg == true
						update_marginal_model_param_k(iterations, obj_graph_prop, obj_mixture_prop, obj_data_prop, k)
						update_likelihood_marginal_to_GP(obj_data_prop, obj_mixture_prop, k)
						update_likelihood_marginal_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
					else
						update_likelihood_conditional_to_GP(obj_data_prop, obj_mixture_prop, k)
						update_likelihood_conditional_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
					end
				end


				k = n_clust
				#update_which(obj_data_mcmc, obj_mixture_mcmc, k)
				if do_marg == true
					update_likelihood_marginal_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
				else
					update_likelihood_conditional_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
				end




        #println("Like")
				#println(MH_ratio)
				for k in 1:(n_clust-1)
					MH_ratio += obj_data_prop.log_likelihood[k] - obj_data_mcmc.log_likelihood[k]
				#	println(k)
				#	println([ obj_data_prop.log_likelihood[k], obj_data_mcmc.log_likelihood[k]])
				#	println(MH_ratio)
				end
				MH_ratio += -obj_data_mcmc.log_likelihood[n_clust]
				#println([ 0.0, obj_data_mcmc.log_likelihood[k]])
				#println(MH_ratio)
        #println("LL", [ obj_data_mcmc.log_likelihood[n_clust]])
        #println([obj_data_mcmc.mu[k]])
        #println(MH_ratio)
        #
        

				#a1 = MH_ratio
				MH_ratio +=
					compute_cohesion(
						obj_cohesion = obj_cohesion_mcmc,
						obj_graph = obj_graph_prop,
						obj_mixture = obj_mixture_prop,
						obj_data = obj_data_prop,
					) - compute_cohesion(
						obj_cohesion = obj_cohesion_mcmc,
						obj_graph = obj_graph_mcmc,
						obj_mixture = obj_mixture_mcmc,
						obj_data = obj_data_mcmc,
					)
				if typeof(obj_cohesion_mcmc) == CohesionFunctionNobs_T2

						ret = compute_cohesion(
						obj_cohesion = obj_cohesion_mcmc,
						obj_graph = obj_graph_mcmc,
						obj_mixture = obj_mixture_mcmc,
						obj_data = obj_data_mcmc,
					)
					if isinf(ret)
						println("Coes Ing")
						MH_ratio = Inf
					end
						
				end
				#a2 = MH_ratio
				#println("Meno", [MH_ratio, (n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]) - (n_clust - 1) * log(obj_mixture_mcmc.prob[1]), -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax=Kmax, nobs=obj_data_mcmc.n_points) + compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax=Kmax, nobs=obj_data_mcmc.n_points)])

				# priors


				MH_ratio += (n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]) - (n_clust - 1) * log(obj_mixture_mcmc.prob[1])
				#  a3 = MH_ratio
				# proposal
				MH_ratio += 
        -compute_proposal_change_cluster_split_merge(from_k = n_clust,	to_k = n_clust_prop, Kmax = Kmax, nobs = obj_data_mcmc.n_points, obj_mixture_from = obj_mixture_mcmc, obj_mixture_to = obj_mixture_prop, index_to = k_prop, obj_data_from = obj_data_mcmc, obj_data_to = obj_data_prop) + 
        compute_proposal_change_cluster_split_merge(from_k = n_clust_prop,	to_k = n_clust, Kmax = Kmax, nobs = obj_data_mcmc.n_points, obj_mixture_from = obj_mixture_prop, obj_mixture_to = obj_mixture_mcmc, index_to = k_prop, obj_data_from = obj_data_prop, obj_data_to = obj_data_mcmc)

				#println([-compute_proposal_change_cluster_split_merge(from_k = n_clust,	to_k = n_clust_prop, Kmax = Kmax, nobs = obj_data_mcmc.n_points, obj_mixture_from = obj_mixture_mcmc, obj_mixture_to = obj_mixture_prop, index_to = k_prop, obj_data_from = obj_data_mcmc, obj_data_to = obj_data_prop),compute_proposal_change_cluster_split_merge(from_k = n_clust_prop,	to_k = n_clust, Kmax = Kmax, nobs = obj_data_mcmc.n_points, obj_mixture_from = obj_mixture_prop, obj_mixture_to = obj_mixture_mcmc, index_to = k_prop, obj_data_from = obj_data_prop, obj_data_to = obj_data_mcmc)])
				#println(MH_ratio)
				#println(mapping_mat)
				#if mod(iterations,20) == 0
				#	println("zz_mcmc = ", obj_mixture_mcmc.cluster)
				#	println("zz_prop = ", obj_mixture_prop.cluster)
				#end
				#a4 = MH_ratio
				#println([a1, a2-a1, a3-a2, a4-a3, trunc(exp(MH_ratio), digits = 2)])

				#println(sort(collect(countmap(obj_mixture_prop.cluster)); by=first))
				#println(sort(collect(countmap(obj_mixture_mcmc.cluster)); by=first))
				#println("A=", -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax=Kmax) + compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax=Kmax))
				#println([n_clust, n_clust_prop, MH_ratio])
				if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)
					do_accept = true
					#println("accept")
				else
					do_accept = false
					#println("reject")
				end


			end

		else
			# ! non so bene perchè ci fosse questa parte
			
		end

		if do_accept
			#  println("accept")
			for k in 1:obj_mixture_prop.Kmax
				copy_from_to(obj_data_prop, obj_data_mcmc, k)
			end
			copy_from_to(obj_mixture_prop, obj_mixture_mcmc)
			copy_from_to(obj_graph_prop, obj_graph_mcmc)

		else

			#println("reject")
			for k in 1:obj_mixture_prop.Kmax
				copy_from_to(obj_data_mcmc, obj_data_prop, k)
			end
			copy_from_to(obj_mixture_mcmc, obj_mixture_prop)
			copy_from_to(obj_graph_mcmc, obj_graph_prop)

		end
		sep_clust_update(obj_mixture_mcmc)
		sep_clust_update(obj_mixture_prop)
		#println("From ", n_clust, " ", n_clust_prop)
		#println(do_accept)
		#println((obj_mixture_mcmc.K[1]))
		#println((miss_edge_mcmc))
		if (obj_mixture_mcmc.K[1]) <= size(miss_edge_mcmc, 1)
			for imiss in (obj_mixture_mcmc.K[1]):size(miss_edge_mcmc, 1)
				miss_edge_mcmc[imiss, :] .= 0
				miss_edge_prop[imiss, :] .= 0
			end
		end
		n_clust = obj_mixture_mcmc.K[1]
		#println("A")
		#println(obj_mixture_mcmc.K[1], " ", obj_mixture_prop.K[1])
		#println(obj_data_mcmc.n_which_obs[1:obj_mixture_mcmc.K[1]], " ", obj_data_prop.n_which_obs[1:obj_mixture_prop.K[1]])
		#println("B")
		#println("Post")
		#println((obj_mixture_mcmc.K[1]))
		#println((miss_edge_mcmc))
	end

end


function sampling_ncluster(
	iterations::Int64,
	obj_graph_mcmc::GraphCluter_Vers8,
	obj_graph_prop::GraphCluter_Vers8,
	obj_mixture_mcmc::TestMixture_V5,
	obj_mixture_prop::TestMixture_V5,
	obj_data_mcmc::TD,
	obj_data_prop::TD,
	obj_prior::PriorsMod1_V7,
	obj_cohesion_mcmc::TC,
	obj_cohesion_prop::TC;
	do_marg::Bool = true,
	n_try_prob::Int64 = 100,
	n_try_n::Int64 = 20,
) where {TD <: GeneralData, TC <: CohesionFunction}


	copy_from_to(obj_mixture_mcmc, obj_mixture_prop)
	copy_from_to(obj_graph_mcmc, obj_graph_prop)
	for k in 1:obj_mixture_prop.Kmax
		copy_from_to(obj_data_mcmc, obj_data_prop, k)
	end
	for k in 1:obj_mixture_mcmc.Kmax
		copy_from_to(obj_data_mcmc, obj_data_prop, k)
	end
	#k_mcmc = obj_mixture_mcmc.K[1]
	Kmax = obj_mixture_mcmc.Kmax

	miss_edge_mcmc = obj_mixture_mcmc.miss_edge
	miss_edge_prop = obj_mixture_prop.miss_edge
	#sep_clust_mcmc = obj_mixture_mcmc.sep_clust
	#sep_clust_prop = obj_mixture_prop.sep_clust

	MH_ratio::Float64 = 0.0


	sd_vector::Vector{Float64} = [0.0001, 0.001, 0.01, 0.5, 1.0]

	do_accept::Bool = false
	n_clust::Int64 = obj_mixture_mcmc.K[1]
	n_clust_prop::Int64 = n_clust
	#log_prob_prop::Float64 = 0.0
	#log_prob_mcmc::Float64 = 0.0


	#prob_proposta_prop::Float64 = 0.0
	#prob_proposta_mcmc::Float64 = 0.0
	#prob_which_prop::Float64 = 0.0
	#prob_which_mcmc::Float64 = 0.0
	#prob_order_prop::Float64 = 0.0
	#prob_order_mcmc::Float64 = 0.0

	is_new::Bool = false
	best_perm::Vector{Int64} = zeros(Int64, Kmax)
	freq_table::Matrix{Int64} = zeros(Int64, Kmax, Kmax)
	for isim in 1:n_try_prob


		obj_mixture_prop.prob[1] =
			rand(Normal(obj_mixture_mcmc.prob[1], sample(sd_vector, 1)[1]))

		MH_ratio = 0.0
		if (obj_mixture_prop.prob[1] > 0.0) & (obj_mixture_prop.prob[1] < 1.0)

			MH_ratio +=
				(n_clust + params(obj_prior.prob)[1] - 2.0) *
				log(obj_mixture_prop.prob[1]) +
				params(obj_prior.prob)[2] * log(1.0 - obj_mixture_prop.prob[1]) -
				log(1.0 - obj_mixture_prop.prob[1]^Kmax)

			MH_ratio -=
				(n_clust + params(obj_prior.prob)[1] - 2.0) *
				log(obj_mixture_mcmc.prob[1]) +
				params(obj_prior.prob)[2] * log(1.0 - obj_mixture_mcmc.prob[1]) -
				log(1.0 - obj_mixture_mcmc.prob[1]^Kmax)

			if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)
				obj_mixture_mcmc.prob[1] = obj_mixture_prop.prob[1]
			else

			end

		end
		obj_mixture_prop.prob[1] = obj_mixture_mcmc.prob[1]
	end
	#println("prob", obj_mixture_mcmc.prob[1])
	for isim in 1:n_try_n

		do_accept = false
		MH_ratio = 0.0

		if n_clust == 1
			n_clust_prop = sample(1:2, 1)[1]
		elseif n_clust == Kmax
			n_clust_prop = sample([Kmax, Kmax - 1], 1)[1]
		else
			n_clust_prop = sample([n_clust - 1, n_clust, n_clust + 1], 1)[1]
		end




		obj_mixture_prop.K[1] = n_clust_prop

		if n_clust_prop != n_clust
			MH_ratio = 0.0
			obj_mixture_prop.K[1] = n_clust_prop

			if n_clust_prop > n_clust # ! siamo in cluster aumentati

				is_new = false

				while is_new == false
					#println("is_new", is_new)
					miss_edge_prop[n_clust_prop-1, :] = obj_graph_prop.graph_st[sample(1:size(obj_graph_prop.graph_st, 1))[1], :]
					#println(miss_edge_prop[n_clust_prop-1, :])
					#println(miss_edge_prop[1:(n_clust_prop-2), :])
					is_new = true
					if n_clust_prop > 2
						for ik in 1:(n_clust_prop-2)

							if (
								miss_edge_prop[n_clust_prop-1, 1] == miss_edge_prop[ik, 1]
							) & (miss_edge_prop[n_clust_prop-1, 2] == miss_edge_prop[ik, 2])
								is_new = false
							end
							if (
								miss_edge_prop[n_clust_prop-1, 2] == miss_edge_prop[ik, 1]
							) & (miss_edge_prop[n_clust_prop-1, 1] == miss_edge_prop[ik, 2])
								is_new = false
							end


						end
					end

				end

				it_worked_zeta = update_zeta(obj_mixture_prop, obj_graph_prop)

				sampling_from_prior(
					iterations,
					n_clust_prop,
					obj_graph_mcmc,
					obj_graph_prop,
					obj_mixture_mcmc,
					obj_mixture_prop,
					obj_data_mcmc,
					obj_data_prop,
					obj_prior,
				)
				#  println("A")
				#println([sort!(unique(obj_mixture_mcmc.cluster)), sort!(unique(obj_mixture_prop.cluster))])
				mapping_mat = matching_cluster_different_sizes!(
					best_perm,
					freq_table,
					obj_mixture_mcmc.cluster,
					obj_mixture_prop.cluster,
				)
				map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust)
				sample_only_w(obj_graph_prop, obj_mixture_prop)
				#  println([sort!(unique(obj_mixture_mcmc.cluster)), sort!(unique(obj_mixture_prop.cluster))])
				for k in 1:(n_clust_prop-1)
					update_which(obj_data_prop, obj_mixture_prop, k)
					#  update_which(obj_data_mcmc, obj_mixture_mcmc, k)
					if do_marg == true
						update_marginal_model_param_k(iterations, obj_graph_prop, obj_mixture_prop, obj_data_prop, k)
						update_likelihood_marginal_to_GP(
							obj_data_prop,
							obj_mixture_prop,
							k,
						)
						#  update_param_cluster(obj_data_mcmc, obj_mixture_mcmc, k, temperature)
					else
						update_likelihood_conditional_to_GP(
							obj_data_prop,
							obj_mixture_prop,
							k,
						)
						#  update_param_cluster_conditional(obj_data_mcmc, obj_mixture_mcmc, k, temperature)
					end


				end
				k = n_clust_prop
				update_which(obj_data_prop, obj_mixture_prop, k)
				if do_marg == true
					update_marginal_model_param_k(iterations, obj_graph_prop, obj_mixture_prop, obj_data_prop, k)
					update_likelihood_marginal_to_GP(obj_data_prop, obj_mixture_prop, k)
				else
					update_likelihood_conditional_to_GP(
						obj_data_prop,
						obj_mixture_prop,
						k,
					)
				end


				for k in 1:n_clust
					MH_ratio +=
						obj_data_prop.log_likelihood[k] - obj_data_mcmc.log_likelihood[k]
				end
				MH_ratio += obj_data_prop.log_likelihood[n_clust_prop]
				MH_ratio +=
					compute_cohesion(
						obj_cohesion = obj_cohesion_mcmc,
						obj_graph = obj_graph_prop,
						obj_mixture = obj_mixture_prop,
						obj_data = obj_data_prop,
					) - compute_cohesion(
						obj_cohesion = obj_cohesion_mcmc,
						obj_graph = obj_graph_mcmc,
						obj_mixture = obj_mixture_mcmc,
						obj_data = obj_data_mcmc,
					)

				#  println([MH_ratio, (n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]), (n_clust - 1) * log(obj_mixture_mcmc.prob[1])])
				# priors
				#println("Piu", [MH_ratio, (n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]) - (n_clust - 1) * log(obj_mixture_mcmc.prob[1]), -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax=Kmax, nobs=obj_data_mcmc.n_points) + compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax=Kmax, nobs=obj_data_mcmc.n_points)])

				MH_ratio +=
					(n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]) -
					(n_clust - 1) * log(obj_mixture_mcmc.prob[1])

				# proposal
				MH_ratio +=
					-compute_proposal_change_cluster(
						from_k = n_clust,
						to_k = n_clust_prop,
						Kmax = Kmax,
						nobs = obj_data_mcmc.n_points,
					) + compute_proposal_change_cluster(
						from_k = n_clust_prop,
						to_k = n_clust,
						Kmax = Kmax,
						nobs = obj_data_mcmc.n_points,
					)
				#println("A=", -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax = Kmax) +compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax = Kmax))


				#println([n_clust, n_clust_prop, MH_ratio, obj_mixture_mcmc.prob[1]])

				if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)
					do_accept = true
				else
					do_accept = false
				end


			end

			if n_clust_prop < n_clust
				MH_ratio = 0.0
				if n_clust_prop > 1
					select_remove = sample(1:(n_clust_prop-1), 1)[1]
					#println("select_remove", select_remove)
					if n_clust_prop > 1
						for imiss in select_remove:(n_clust_prop-1)
							miss_edge_prop[imiss, :] = miss_edge_mcmc[imiss+1, :]
						end
					end
				end

				it_worked_zeta = update_zeta(obj_mixture_prop, obj_graph_prop)
				#println("A")
				#println([sort!(unique(obj_mixture_mcmc.cluster)), sort!(unique(obj_mixture_prop.cluster))])
				mapping_mat = matching_cluster_different_sizes!(
					best_perm,
					freq_table,
					obj_mixture_mcmc.cluster,
					obj_mixture_prop.cluster,
				)
				map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust_prop)
				sample_only_w(obj_graph_prop, obj_mixture_prop)


				#println("A")
				mapping_mat = change_label_cluster_and_parameters!(
					obj_data_prop,
					obj_mixture_mcmc,
					obj_mixture_prop.cluster,
					obj_data_mcmc,
				)
				map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust_prop)



				#    println([sort!(unique(obj_mixture_mcmc.cluster)), sort!(unique(obj_mixture_prop.cluster))])

				for k in 1:n_clust_prop
					update_which(obj_data_prop, obj_mixture_prop, k)
					#  update_which(obj_data_mcmc, obj_mixture_mcmc, k)

					if do_marg == true
						update_marginal_model_param_k(iterations, obj_graph_prop, obj_mixture_prop, obj_data_prop, k)
						update_likelihood_marginal_to_GP(obj_data_prop, obj_mixture_prop, k)
						#  update_param_cluster(obj_data_mcmc, obj_mixture_mcmc, k, temperature)
					else
						update_likelihood_conditional_to_GP(obj_data_prop, obj_mixture_prop, k)
						#update_param_cluster_conditional(obj_data_mcmc, obj_mixture_mcmc, k, temperature)
					end
				end


				k = n_clust
				#update_which(obj_data_mcmc, obj_mixture_mcmc, k)
				if do_marg == true
					 update_likelihood_marginal_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
				else
					update_likelihood_conditional_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
				end





				for k in 1:(n_clust-1)
					MH_ratio +=
						obj_data_prop.log_likelihood[k] - obj_data_mcmc.log_likelihood[k]
				end
				MH_ratio += -obj_data_mcmc.log_likelihood[n_clust]
				#a1 = MH_ratio
				MH_ratio +=
					compute_cohesion(
						obj_cohesion = obj_cohesion_mcmc,
						obj_graph = obj_graph_prop,
						obj_mixture = obj_mixture_prop,
						obj_data = obj_data_prop,
					) - compute_cohesion(
						obj_cohesion = obj_cohesion_mcmc,
						obj_graph = obj_graph_mcmc,
						obj_mixture = obj_mixture_mcmc,
						obj_data = obj_data_mcmc,
					)
				#a2 = MH_ratio
				#println("Meno", [MH_ratio, (n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]) - (n_clust - 1) * log(obj_mixture_mcmc.prob[1]), -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax=Kmax, nobs=obj_data_mcmc.n_points) + compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax=Kmax, nobs=obj_data_mcmc.n_points)])

				# priors


				MH_ratio +=
					(n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]) -
					(n_clust - 1) * log(obj_mixture_mcmc.prob[1])
				#  a3 = MH_ratio
				# proposal
				MH_ratio +=
					-compute_proposal_change_cluster(
						from_k = n_clust,
						to_k = n_clust_prop,
						Kmax = Kmax,
						nobs = obj_data_mcmc.n_points,
					) + compute_proposal_change_cluster(
						from_k = n_clust_prop,
						to_k = n_clust,
						Kmax = Kmax,
						nobs = obj_data_mcmc.n_points,
					)
				#a4 = MH_ratio
				#println([a1, a2-a1, a3-a2, a4-a3, trunc(exp(MH_ratio), digits = 2)])

				#println(sort(collect(countmap(obj_mixture_prop.cluster)); by=first))
				#println(sort(collect(countmap(obj_mixture_mcmc.cluster)); by=first))
				#println("A=", -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax=Kmax) + compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax=Kmax))
				#println([n_clust, n_clust_prop, MH_ratio])
				if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)
					do_accept = true
					#  println("accept")
				else
					do_accept = false
					#println("reject")
				end


			end

		else
			# ! non so bene perchè ci fosse questa parte
			#### sono uguali
			#if n_clust_prop >1
			#  is_new = false
			#  select_remove = sample(1:(n_clust-1), 1)[1]
			#  while is_new == false
			#    #println("is_new", is_new)
			#    miss_edge_prop[select_remove, :] = obj_graph_prop.graph_st[sample(1:size(obj_graph_prop.graph_st, 1))[1], :]
			#    #println(miss_edge_prop[n_clust_prop-1, :])
			#    #println(miss_edge_prop[1:(n_clust_prop-2), :])
			#    is_new = true
			#    if n_clust_prop > 2
			#      for ik in 1:(n_clust-1)
			#        if select_remove != ik
			#          if (miss_edge_prop[select_remove, 1] == miss_edge_prop[ik, 1]) & (miss_edge_prop[select_remove, 2] == miss_edge_prop[ik, 2])
			#            is_new = false
			#          end
			#          if (miss_edge_prop[select_remove, 2] == miss_edge_prop[ik, 1]) & (miss_edge_prop[select_remove, 1] == miss_edge_prop[ik, 2])
			#            is_new = false
			#          end
			#        end



			#      end
			#    end

			#  end

			#  it_worked_zeta = update_zeta(obj_mixture_prop, obj_graph_prop)

			#  #sampling_from_prior(iterations,
			#  #  n_clust_prop,
			#  #  obj_graph_mcmc,
			#  #  obj_graph_prop,
			#  #  obj_mixture_mcmc,
			#  #  obj_mixture_prop,
			#  #  obj_data_mcmc,
			#  #  obj_data_prop,
			#  #  obj_prior)
			#  #  println("A")
			#  #println([sort!(unique(obj_mixture_mcmc.cluster)), sort!(unique(obj_mixture_prop.cluster))])
			#  mapping_mat = matching_cluster!(best_perm, freq_table, obj_mixture_mcmc.cluster, obj_mixture_prop.cluster)
			#  map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust)
			#  #  println([sort!(unique(obj_mixture_mcmc.cluster)), sort!(unique(obj_mixture_prop.cluster))])
			#  for k in 1:n_clust
			#    update_which(obj_data_prop, obj_mixture_prop, k)
			#    update_param_cluster(obj_data_prop, obj_mixture_prop, k, temperature)
			#  end
			#  MH_ratio = 0.0
			#  for k in 1:n_clust
			#    MH_ratio += obj_data_prop.log_likelihood[k]   - obj_data_mcmc.log_likelihood[k]  
			#  end
			#  MH_ratio += compute_cohesion(obj_cohesion_mcmc, obj_mixture_prop) - compute_cohesion(obj_cohesion_mcmc, obj_mixture_mcmc)
			#  #  println("Uguale", [MH_ratio])

			#  #
			#  #
			#  #  println([MH_ratio, (n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]), (n_clust - 1) * log(obj_mixture_mcmc.prob[1])])
			#  # priors
			#  #MH_ratio += (n_clust_prop - 1) * log(obj_mixture_mcmc.prob[1]) - (n_clust - 1) * log(obj_mixture_mcmc.prob[1])

			#  # proposal
			#  #MH_ratio += -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax=Kmax, nobs=obj_data_mcmc.n_points) + compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax=Kmax, nobs=obj_data_mcmc.n_points)
			#  #println("A=", -compute_proposal_change_cluster(from_k=n_clust, to_k=n_clust_prop, Kmax = Kmax) +compute_proposal_change_cluster(from_k=n_clust_prop, to_k=n_clust, Kmax = Kmax))


			#  if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)
			#    do_accept = true
			#  else
			#    do_accept = false
			#  end
			#else

			#  do_accept = false

			#end


		end

		if do_accept
			#  println("accept")
			for k in 1:obj_mixture_prop.Kmax
				copy_from_to(obj_data_prop, obj_data_mcmc, k)
			end
			copy_from_to(obj_mixture_prop, obj_mixture_mcmc)
			copy_from_to(obj_graph_prop, obj_graph_mcmc)

		else

			#println("reject")
			for k in 1:obj_mixture_prop.Kmax
				copy_from_to(obj_data_mcmc, obj_data_prop, k)
			end
			copy_from_to(obj_mixture_mcmc, obj_mixture_prop)
			copy_from_to(obj_graph_mcmc, obj_graph_prop)

		end
		sep_clust_update(obj_mixture_mcmc)
		sep_clust_update(obj_mixture_prop)
		#println("From ", n_clust, " ", n_clust_prop)
		#println(do_accept)
		#println((obj_mixture_mcmc.K[1]))
		#println((miss_edge_mcmc))
		if (obj_mixture_mcmc.K[1]) <= size(miss_edge_mcmc, 1)
			for imiss in (obj_mixture_mcmc.K[1]):size(miss_edge_mcmc, 1)
				miss_edge_mcmc[imiss, :] .= 0
				miss_edge_prop[imiss, :] .= 0
			end
		end
		n_clust = obj_mixture_mcmc.K[1]
		#println("A")
		#println(obj_mixture_mcmc.K[1], " ", obj_mixture_prop.K[1])
		#println(obj_data_mcmc.n_which_obs[1:obj_mixture_mcmc.K[1]], " ", obj_data_prop.n_which_obs[1:obj_mixture_prop.K[1]])
		#println("B")
		#println("Post")
		#println((obj_mixture_mcmc.K[1]))
		#println((miss_edge_mcmc))
	end

end


function compute_proposal_change_cluster(;
	from_k::Int64,
	to_k::Int64,
	Kmax::Int64,
	nobs::Int64,
)::Float64

	prob_proposal::Float64 = 0.0
	prob_which::Float64 = 0.0
	prob_order::Float64 = 0.0
	prob_node::Float64 = 0.0

	if from_k == 1
		prob_proposal = -log(1.0)



	elseif from_k == Kmax
		prob_proposal = -log(1.0)

	else

		prob_proposal = -log(2.0)


	end
	if to_k < from_k
		return prob_proposal - logfactorial(to_k) - log(from_k - 1) - log(Kmax - to_k)
	else
		return prob_proposal - logfactorial(to_k) - log(Kmax - from_k)
	end


end




