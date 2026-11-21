function spatial_cluster_v1(;
	iter_mcmc::@NamedTuple{iterations::Int64, burnin::Int64, thin::Int64, n_chains::Int64} = (
		iterations = 1000,
		burnin = 100,
		thin = 1,
		n_chains = 1,
	),
	obj_graph::GraphCluter_Vers8,
	obj_cluster::TestMixture_V5,
	obj_data::TD,
	obj_prior::PriorsMod1_V7,
	amcmc::Vector{MultiType1_V3},
	amcmc_w::Matrix{UniType1_V5},
	amcmc_phi::Vector{UniType1_V5},
	amcmc_sigma2::Vector{UniType1_V5},
	amcmc_tau2::Vector{UniType1_V5},
	cohesion::TC,
) where {TD <: GeneralData, TC <: CohesionFunction}

	# indices
	n_points = obj_data.n_points



	obj_graph_mcmc::GraphCluter_Vers8 = GraphCluter_Vers8(
		graph = obj_graph.graph,
		weight_mat = deepcopy(obj_graph.weight_mat),
		coords = obj_graph.coords,
		covariates = obj_graph.covariates,
		predictors = deepcopy(obj_graph.predictors),
	)
	obj_graph_prop::GraphCluter_Vers8 = GraphCluter_Vers8(
		graph = obj_graph.graph,
		weight_mat = deepcopy(obj_graph.weight_mat),
		coords = obj_graph.coords,
		covariates = obj_graph.covariates,
		predictors = deepcopy(obj_graph.predictors),
	)

	obj_mixture_mcmc::TestMixture_V5 = TestMixture_V5(
		Kmax = obj_cluster.Kmax,
		miss_edge_init = deepcopy(obj_cluster.miss_edge),
		obj_graph = obj_graph_mcmc,
		K_init = obj_cluster.K[1],
	)[1]

	obj_mixture_prop::TestMixture_V5 = TestMixture_V5(
		Kmax = obj_cluster.Kmax,
		miss_edge_init = deepcopy(obj_cluster.miss_edge),
		obj_graph = obj_graph_prop,
		K_init = obj_cluster.K[1],
	)[1]


	if typeof(obj_data) == GpDataMarginalized_Vers9
		obj_data_mcmc = GpDataMarginalized_Vers9(
			obs = obj_data.obs,
			gp_init = deepcopy(obj_data.gp),
			mu_init = deepcopy(obj_data.mu),
			sigma2_init = deepcopy(obj_data.sigma2),
			tau2_init = deepcopy(obj_data.tau2),
			rho_init = deepcopy(obj_data.rho),
			obj_mixture = obj_mixture_mcmc,
			obj_graph = obj_graph_mcmc
		)

		obj_data_prop = GpDataMarginalized_Vers9(
			obs = obj_data.obs,
			gp_init = deepcopy(obj_data.gp),
			mu_init = deepcopy(obj_data.mu),
			sigma2_init = deepcopy(obj_data.sigma2),
			tau2_init = deepcopy(obj_data.tau2),
			rho_init = deepcopy(obj_data.rho),
			obj_mixture = obj_mixture_mcmc,
			obj_graph = obj_graph_mcmc
		)
	elseif typeof(obj_data) == IndData_V1

		obj_data_mcmc = IndData_V1(
			obs = obj_data.obs,
			mu_init = deepcopy(obj_data.mu),
			tau2_init = deepcopy(obj_data.tau2),
			obj_mixture = obj_mixture_mcmc,
			obj_graph = obj_graph_mcmc,
		)

		obj_data_prop = IndData_V1(
			obs = obj_data.obs,
			mu_init = deepcopy(obj_data.mu),
			tau2_init = deepcopy(obj_data.tau2),
			obj_mixture = obj_mixture_mcmc,
			obj_graph = obj_graph_mcmc,
		)

	elseif typeof(obj_data) == LEROUXnoNugget_Vers6
		
		obj_data_mcmc = LEROUXnoNugget_Vers6(
			obs = obj_data.obs,
			mu_init = deepcopy(obj_data.mu),
			tau2_init = deepcopy(obj_data.tau2),
			rho_init = deepcopy(obj_data.rho),
			obj_mixture = obj_mixture_mcmc,
			obj_graph = obj_graph_mcmc,
		)

		obj_data_prop = LEROUXnoNugget_Vers6(
			obs = obj_data.obs,
			mu_init = deepcopy(obj_data.mu),
			tau2_init = deepcopy(obj_data.tau2),
			rho_init = deepcopy(obj_data.rho),
			obj_mixture = obj_mixture_mcmc,
			obj_graph = obj_graph_mcmc,
		)

	else
		error("V1")
	end





	adaptive_mcmc::Vector{MultiType1_V3} = [
		MultiType1_V3(
			parameters = amcmc[k].par_acc,
			cov_init = amcmc[k].cov_init,
			lambda_init = amcmc[k].lambda_init,
			diag_mat = amcmc[k].diag_mat,
			target_alpha = amcmc[k].target_alpha,
			iter_start = 1,
			iter_end = deepcopy(amcmc[k].iter_end),
			par_a = deepcopy(amcmc[k].par_a),
			par_b = deepcopy(amcmc[k].par_b),
		) for k in 1:size(amcmc, 1)
	]

	obj_cohesion_mcmc = create_same_object(cohesion)
	obj_cohesion_prop = create_same_object(cohesion)

	## iterations
	iterations = iter_mcmc.iterations
	burnin = iter_mcmc.burnin
	thin = iter_mcmc.thin
	sample_to_save = Int64(floor((iterations - burnin) / thin))
	thin_burnin = burnin
	iterations::Int64 = 0
	p2 = Progress(
		burnin + (sample_to_save - 1) * thin,
		desc = "iterations ",
		offset = 0,
		showspeed = true,
	)



	# output mcmc
	zeta_out = zeros(Int64, n_points, sample_to_save)
	K_out = zeros(Int64, sample_to_save)
	miss_edge_out = zeros(Int64, sample_to_save, 2 * (obj_mixture_mcmc.Kmax - 1))
	spanning_tree_out = zeros(Int64, n_points - 1, 2, sample_to_save)
	likelihood_out = zeros(Float64, obj_mixture_mcmc.Kmax ,sample_to_save)

	### which w
	mat_index_w_all::Matrix{Float64} = zeros(Int64, n_points, n_points)

	for irow in 1:size(obj_graph_mcmc.neigh_graph, 1)

		for icol_app in 1:size(obj_graph_mcmc.neigh_graph[irow], 1)

			icol = obj_graph_mcmc.neigh_graph[irow][icol_app]
			mat_index_w_all[irow, icol] = 1

		end

	end


	index_node_weight_mat::Vector{Int64} = findall(x -> x != 0, mat_index_w_all[:])
	w_index_out = zeros(Float64, size(index_node_weight_mat, 1), sample_to_save)

	sep_clust_out = zeros(Int64, obj_mixture_mcmc.Kmax - 1, 2, sample_to_save)
	miss_edge_out = zeros(Int64, obj_mixture_mcmc.Kmax - 1, 2, sample_to_save)

	n_cluster_out = zeros(Int64, sample_to_save)

	mu_out = zeros(Float64, obj_mixture_mcmc.Kmax, sample_to_save)
	tau2_out = zeros(Float64, obj_mixture_mcmc.Kmax, sample_to_save)

	if typeof(obj_data) == GpDataMarginalized_Vers9
		sigma2_out = zeros(Float64, obj_mixture_mcmc.Kmax, sample_to_save)
		rho_out = zeros(Float64, obj_mixture_mcmc.Kmax, sample_to_save)
		gp_out = zeros(Float64, n_points, obj_mixture_mcmc.Kmax, sample_to_save)
	elseif typeof(obj_data) == IndData_V1
		sigma2_out = zeros(Float64, 0, 0)
		rho_out = zeros(Float64, 0, 0)
		gp_out = zeros(Float64, 0, 0, 0)
	elseif typeof(obj_data) == LEROUXnoNugget_Vers6

		sigma2_out = zeros(Float64, 0, 0)
		rho_out = zeros(Float64, obj_mixture_mcmc.Kmax, sample_to_save)

		gp_out = zeros(Float64, 0, 0, 0)

	else
		error("V1")
	end


	predictors_out = zeros(Float64, size(obj_graph_mcmc.predictors, 1), sample_to_save)

	for k in 1:obj_mixture_mcmc.K[1]
		#println("k", k)
		update_likelihood_conditional_to_GP(obj_data_mcmc, obj_mixture_mcmc, k::Int64)
	end


	### adapt 



	#which_data_to_temp::Vector{Int64} = collect(1:n_temps) ## il primo elemento mi dice quale tra le temperature è associata al dataset 1
	#which_first::Int64 = 1

	## compute spanning tree
	index_visited::Vector{Int64} = zeros(Int64, obj_graph_mcmc.n_points)
	bool_is_the_same::Bool = true
	index_visited .= 0
	update_st(obj_graph_mcmc, index_visited)
	it_worked_zeta = update_zeta(obj_mixture_mcmc, obj_graph_mcmc)
	for k in 1:obj_mixture_mcmc.K[1]
		update_which(obj_data_mcmc, obj_mixture_mcmc, k)
		update_likelihood_conditional_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
	end

	println([sample_to_save, thin_burnin, burnin, iterations, thin])
	do_marg = true
	if typeof(obj_data) == GpDataMarginalized_Vers9
		do_marg = false
	elseif typeof(obj_data) == IndData_V1
		do_marg = true
	elseif typeof(obj_data) == LEROUXnoNugget_Vers6

		do_marg = true
	else
		error("V1")
	end

do_marg = true
	for iMCMC in 1:sample_to_save
		for jMCMC in 1:thin_burnin

			iterations += 1

			ProgressMeter.next!(
				p2;
				showvalues = [
					(:iterations, iterations),
					(:cc, sort(collect(countmap(obj_mixture_mcmc.cluster)); by = first))],
			)

      # DESCRIPTION: Per i modelli possibili, uso il modello condizionato al GP perchè è più veloce computazionalmente
			#println(do_marg)
			#println(typeof(obj_data_mcmc))
		#	println("tt")
      if do_marg == true
				to_marginal_model(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop, obj_prior)
			else
				to_conditional_model(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop, obj_prior)
			end
			#println("sdsdsds")
      
			
			sampling_w(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop, obj_prior,   obj_cohesion_mcmc, obj_cohesion_prop, amcmc_w; marg=false)
      sampling_separator_change_mst_all(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop,  obj_cohesion_mcmc, obj_cohesion_prop; do_marg=false)
			sampling_separator_multiple_try(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop,  obj_cohesion_mcmc, obj_cohesion_prop; do_marg=do_marg, n_try = 100)
			
			#if typeof(obj_data) == LEROUXnoNugget_Vers6

			#else
			#	sampling_separator_jump_multiple_try(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop,   obj_cohesion_mcmc, obj_cohesion_prop; do_marg=do_marg, n_try = 20)
			#end
			
			
      
      ### ! campiono con la marginale
			
			to_marginal_model(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop, obj_prior)
			sampling_all_parameters_marginal_to_gp(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop, obj_prior,   adaptive_mcmc, amcmc_phi, amcmc_tau2)
      
    
			split_and_merge(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop, obj_prior, obj_cohesion_mcmc, obj_cohesion_prop,   n_try_prob = 100, n_try_n = 1, do_marg = true)
      
			#sampling_ncluster(iterations, obj_graph_mcmc, obj_graph_prop, obj_mixture_mcmc, obj_mixture_prop, obj_data_mcmc, obj_data_prop, obj_prior, obj_cohesion_mcmc, obj_cohesion_prop,   n_try_prob = 100, n_try_n = 1, do_marg = true)

      sample_cohesion_par(obj_cohesion_mcmc, obj_graph_mcmc, obj_mixture_mcmc, obj_data_mcmc, obj_prior )
      # ! fine
			


			
			
		end
		thin_burnin = thin
		## sample_to_save


		zeta_out[:, iMCMC] = obj_mixture_mcmc.cluster
		spanning_tree_out[:, :, iMCMC] = obj_graph_mcmc.graph_st
		w_index_out[:, iMCMC] = obj_graph_mcmc.weight_mat[index_node_weight_mat]



		sep_clust_out[:, :, iMCMC] = obj_mixture_mcmc.sep_clust
		miss_edge_out[:, :, iMCMC] = obj_mixture_mcmc.miss_edge
		n_cluster_out[iMCMC] = obj_mixture_mcmc.K[1]

		mu_out[:, iMCMC] = obj_data_mcmc.mu
		tau2_out[:, iMCMC] = obj_data_mcmc.tau2


		predictors_out[:, iMCMC] = obj_graph_mcmc.predictors

		for k in 1:obj_mixture_mcmc.K[1]
			likelihood_out[k, iMCMC] = obj_data_mcmc.log_likelihood[k]
		end
		

		if typeof(obj_data) == GpDataMarginalized_Vers9
			sigma2_out[:, iMCMC] = obj_data_mcmc.sigma2
			rho_out[:, iMCMC] = obj_data_mcmc.rho
			gp_out[:, :, iMCMC] = obj_data_mcmc.gp
		elseif typeof(obj_data) == IndData_V1

		elseif typeof(obj_data) == LEROUXnoNugget_Vers6

			rho_out[:, iMCMC] = obj_data_mcmc.rho
		else
			error("V1")
		end

		#K_out = zeros(Int64, sample_to_save)
		#miss_edge_out = zeros(Int64, sample_to_save, 2 * (Kmax - 1))
	end

	return (
		iter_mcmc = iter_mcmc,
		index_node_weight_mat = index_node_weight_mat,
		zeta_out = zeta_out,
		spanning_tree_out = spanning_tree_out,
		w_index_out = w_index_out,
		sep_clust_out = sep_clust_out,
		miss_edge_out = miss_edge_out,
		n_cluster_out = n_cluster_out,
		mu_out = mu_out,
		tau2_out = tau2_out,
		sigma2_out = sigma2_out,
		rho_out = rho_out,
		gp_out = gp_out,
		predictors_out = predictors_out,
		likelihood_out = likelihood_out,
	)


end





