function sample_only_w(obj_graph::GraphCluter_Vers8, obj_mixture::TestMixture_V5)
  
  n_clust::Int64 = obj_mixture.K[1]
  for irow = 1:size(obj_graph.neigh_graph, 1)

    for icol_app = 1:size(obj_graph.neigh_graph[irow], 1)

      icol = obj_graph.neigh_graph[irow][icol_app]

      zrow = obj_mixture.cluster[irow]
      zcol = obj_mixture.cluster[icol]

      # creo il nuovo MST che è coerente con la partizione corrente
      #if irow == 112 | icol == 112
      #  println("w ", obj_graph_mcmc.weight_mat.data[irow, icol])
      #  println("irow = ", irow)
      #  println("icol = ", icol)
      #end
      if zrow != zcol
        obj_graph.weight_mat.data[irow, icol] = rand(Uniform(0.9, 1.0))
        obj_graph.weight_mat.data[icol, irow] = obj_graph.weight_mat.data[irow, icol]
      else
        obj_graph.weight_mat.data[irow, icol] = rand(Uniform(0.4, 0.6))
        obj_graph.weight_mat.data[icol, irow] = obj_graph.weight_mat.data[irow, icol]
      end
      #if irow == 112 | icol == 112
      #  println("ws ", obj_graph_mcmc.weight_mat.data[irow, icol])
      #end


    end

  end
  if n_clust > 1
    for k in 1:(n_clust-1)
      obj_graph.weight_mat.data[obj_mixture.miss_edge[k, 1], obj_mixture.miss_edge[k, 2]] = rand(Uniform(0.0, 0.1))
      obj_graph.weight_mat.data[obj_mixture.miss_edge[k, 2], obj_mixture.miss_edge[k, 1]] = obj_graph.weight_mat.data[obj_mixture.miss_edge[k, 1], obj_mixture.miss_edge[k, 2]]
    end

  end

end  

function sampling_w(
	iterations::Int64,
	obj_graph_mcmc::GraphCluter_Vers8,
	obj_graph_prop::GraphCluter_Vers8,
	obj_mixture_mcmc::TestMixture_V5,
	obj_mixture_prop::TestMixture_V5,
	obj_data_mcmc::TD,
	obj_data_prop::TD,
	obj_prior::PriorsMod1_V7,
	obj_cohesion_mcmc::TC,
	obj_cohesion_prop::TC,
	amcmc_w::Matrix{UniType1_V5};
	marg::Bool = false,
) where {TD <: GeneralData, TC <: CohesionFunction}

  n_clust::Int64 = obj_mixture_mcmc.K[1]
  icol::Int64 = 0
  sd_vector::Vector{Float64} = [0.0001, 0.001, 0.01, 0.5, 1.0]
  z_sample::Float64 = 0.0
  index_visited::Vector{Int64} = zeros(Int64, obj_graph_mcmc.n_points)
  bool_is_the_same::Bool = false
  iter_app::Int64 = 0
  it_worked_zeta::Bool = false
  do_accept::Bool = false

  node_a::Int64 = 0
  node_b::Int64 = 0
  #xbeta::Float64 = 0.0
  #var_beta::Matrix{Float64} = zeros(Float64, size(obj_graph_mcmc.predictors, 1), size(obj_graph_mcmc.predictors, 1))
  #mean_beta::Vector{Float64} = zeros(Float64, size(obj_graph_mcmc.predictors, 1))
  #MH_ratio::Float64 = 0.0

  #freq_table::Matrix{Int64} = zeros(Float64, n_clust, n_clust)
  #best_sum::Float64 = 0.0
  #best_perm::Vector{Int64} = zeros(Float64, n_clust)

  #println("pre = ", obj_mixture_mcmc.cluster)
  #update_zeta(obj_mixture_mcmc, obj_graph_mcmc)
  #println("post = ", obj_mixture_mcmc.cluster)
  zrow::Int64 = 0
  zcol::Int64 = 0

  #old_w = deepcopy(obj_graph_mcmc.weight_mat.data)
  #@save "/Users/gianlucamastrantonio/Politecnico di Torino Staff Dropbox/Gianluca Mastrantonio/lavori/ClusterSpaziale/PkgSpatClust/testout/old_w.jld2" old_w

  for irow = 1:size(obj_graph_mcmc.neigh_graph, 1)

    for icol_app = 1:size(obj_graph_mcmc.neigh_graph[irow], 1)

      icol = obj_graph_mcmc.neigh_graph[irow][icol_app]

      zrow = obj_mixture_mcmc.cluster[irow]
      zcol = obj_mixture_mcmc.cluster[icol]

      # creo il nuovo MST che è coerente con la partizione corrente
      #if irow == 112 | icol == 112
      #  println("w ", obj_graph_mcmc.weight_mat.data[irow, icol])
      #  println("irow = ", irow)
      #  println("icol = ", icol)
      #end
      if zrow != zcol
        obj_graph_mcmc.weight_mat.data[irow, icol] = rand(Uniform(0.9, 1.0))
        obj_graph_mcmc.weight_mat.data[icol, irow] = obj_graph_mcmc.weight_mat.data[irow, icol]
      else
        obj_graph_mcmc.weight_mat.data[irow, icol] = rand(Uniform(0.4, 0.6))
        obj_graph_mcmc.weight_mat.data[icol, irow] = obj_graph_mcmc.weight_mat.data[irow, icol]
      end
      #if irow == 112 | icol == 112
      #  println("ws ", obj_graph_mcmc.weight_mat.data[irow, icol])
      #end


    end

  end
  if n_clust > 1
    for k in 1:(n_clust-1)
      obj_graph_mcmc.weight_mat.data[obj_mixture_mcmc.miss_edge[k, 1], obj_mixture_mcmc.miss_edge[k, 2]] = rand(Uniform(0.0, 0.1))
      obj_graph_mcmc.weight_mat.data[obj_mixture_mcmc.miss_edge[k, 2], obj_mixture_mcmc.miss_edge[k, 1]] = obj_graph_mcmc.weight_mat.data[obj_mixture_mcmc.miss_edge[k, 1], obj_mixture_mcmc.miss_edge[k, 2]]
    end
end
    index_visited .= 0
    update_st(obj_graph_mcmc, index_visited)
    ## controllo se è compatibile con la partizione esistente
    bool_is_the_same = true

    it_worked_zeta = update_zeta(obj_mixture_prop, obj_graph_mcmc)
    #println("it_worked_zeta = ", it_worked_zeta)
    # controllo che i divisori sono possibili
    for ik = 1:(n_clust-1)

      node_a = obj_mixture_prop.miss_edge[ik, 1]
      node_b = obj_mixture_prop.miss_edge[ik, 2]

      bool_is_the_same = bool_is_the_same & ((node_b in obj_graph_mcmc.neigh_st[node_a]) || (node_a in obj_graph_mcmc.neigh_st[node_b]))


    end

    #new_clust = obj_mixture_prop.cluster
    #@save "/Users/gianlucamastrantonio/Politecnico di Torino Staff Dropbox/Gianluca Mastrantonio/lavori/ClusterSpaziale/PkgSpatClust/testout/new_clust.jld2" new_clust
    #old_clust = obj_mixture_mcmc.cluster
    #@save "/Users/gianlucamastrantonio/Politecnico di Torino Staff Dropbox/Gianluca Mastrantonio/lavori/ClusterSpaziale/PkgSpatClust/testout/old_clust.jld2" old_clust

    if bool_is_the_same
      if it_worked_zeta == false

        println("zz=", obj_mixture_prop.cluster)
        println("a=", obj_mixture_prop.miss_edge)
        println("b=", obj_mixture_prop.sep_clust)
        error("didn't work 2")
      end
      # controllo zeta
      bool_is_the_same = randindex(obj_mixture_prop.cluster, obj_mixture_mcmc.cluster)[2] == 1

      #println("a = ", obj_mixture_prop.cluster)
      #println("b = ", obj_mixture_mcmc.cluster)
      if bool_is_the_same
        #obj_mixture_mcmc.cluster .= obj_mixture_prop.cluster


        copy_from_to(obj_mixture_mcmc, obj_mixture_prop)
        copy_from_to(obj_graph_mcmc, obj_graph_prop)

		

      else

        error("Didn't work")
      end

    else
      return nothing
      error("Not the same")

    end


  


  #new = deepcopy(obj_graph_mcmc.neigh_st)
  #@save "/Users/gianlucamastrantonio/Politecnico di Torino Staff Dropbox/Gianluca Mastrantonio/lavori/ClusterSpaziale/PkgSpatClust/testout/new_st.jld2" new
  #edge = obj_mixture_mcmc.miss_edge
  #@save "/Users/gianlucamastrantonio/Politecnico di Torino Staff Dropbox/Gianluca Mastrantonio/lavori/ClusterSpaziale/PkgSpatClust/testout/edge.jld2" edge

  #R"""save($new, file = "/Users/gianlucamastrantonio/Politecnico di Torino Staff Dropbox/Gianluca Mastrantonio/lavori/ClusterSpaziale/PkgSpatClust/testout/new_st.Rdata")"""

  #edge = obj_mixture_prop.miss_edge
  #R"""save($edge, file = "/Users/gianlucamastrantonio/Politecnico di Torino Staff Dropbox/Gianluca Mastrantonio/lavori/ClusterSpaziale/PkgSpatClust/testout/edge.Rdata")"""




for irow = 1:size(obj_graph_mcmc.neigh_graph, 1)

    for icol_app = 1:size(obj_graph_mcmc.neigh_graph[irow], 1)

      icol = obj_graph_mcmc.neigh_graph[irow][icol_app]

      zrow = obj_mixture_mcmc.cluster[irow]
      zcol = obj_mixture_mcmc.cluster[icol]

      # creo il nuovo MST che è coerente con la partizione corrente
      #if irow == 112 | icol == 112
      #  println("w ", obj_graph_mcmc.weight_mat.data[irow, icol])
      #  println("irow = ", irow)
      #  println("icol = ", icol)
      #end
      if zrow != zcol
        
        #@assert obj_graph_mcmc.weight_mat.data[irow, icol] >= 0.9 && obj_graph_mcmc.weight_mat.data[irow, icol] <= 1.0
        #@assert obj_graph_mcmc.weight_mat.data[icol, irow] == obj_graph_mcmc.weight_mat.data[irow, icol]
        
      else
        
        @assert obj_graph_mcmc.weight_mat.data[irow, icol] >= 0.4 && obj_graph_mcmc.weight_mat.data[irow, icol] <= 0.6
        @assert obj_graph_mcmc.weight_mat.data[icol, irow] == obj_graph_mcmc.weight_mat.data[irow, icol]
        
      end
      #if irow == 112 | icol == 112
      #  println("ws ", obj_graph_mcmc.weight_mat.data[irow, icol])
      #end


    end

  end

#obj_mixture_prop_save = obj_mixture_prop
#		obj_mixture_mcmc_save = obj_mixture_mcmc
#		obj_graph_prop_save = obj_graph_prop
#		obj_graph_mcmc_save = obj_graph_mcmc

#		@save "/Users/gianlucamastrantonio/Politecnico di Torino Staff Dropbox/Gianluca Mastrantonio/lavori/ClusterSpaziale/Article codes/Simulations/test_out/test.jld2" obj_mixture_prop_save obj_mixture_mcmc_save obj_graph_prop_save obj_graph_mcmc_save
#		error("WWW")

end




#function sampling_w(
#	iterations::Int64,
#	obj_graph_mcmc::GraphCluter_Vers8,
#	obj_graph_prop::GraphCluter_Vers8,
#	obj_mixture_mcmc::TestMixture_V5,
#	obj_mixture_prop::TestMixture_V5,
#	obj_data_mcmc::TD,
#	obj_data_prop::TD,
#	obj_prior::PriorsMod1_V7,
#	obj_cohesion_mcmc::TC,
#	obj_cohesion_prop::TC,
#	amcmc_w::Matrix{UniType1_V5};
#	marg::Bool = false,
#) where {TD <: GeneralData, TC <: CohesionFunction}

#	n_clust::Int64 = obj_mixture_mcmc.K[1]
#	icol::Int64 = 0
#	sd_vector::Vector{Float64} = [0.001, 0.01, 0.05]
#	z_sample::Float64 = 0.0
#	index_visited::Vector{Int64} = zeros(Int64, obj_graph_mcmc.n_points)
#	bool_is_the_same::Bool = false
#	iter_app::Int64 = 0
#	it_worked_zeta::Bool = false
#	do_accept::Bool = false

#	node_a::Int64 = 0
#	node_b::Int64 = 0

#	zrow::Int64 = 0
#	zcol::Int64 = 0


#	copy_from_to(obj_mixture_mcmc, obj_mixture_prop)
#	copy_from_to(obj_graph_mcmc, obj_graph_prop)
#	for k in 1:obj_mixture_prop.Kmax
#		copy_from_to(obj_data_mcmc, obj_data_prop, k)
#	end
#	#for k in 1:n_clust
#	#	update_which(obj_data_mcmc, obj_mixture_mcmc, k)
#	#	if marg == true
#	#		update_likelihood_marginal_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
#	#	else
#	#		update_likelihood_conditional_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
#	#	end
#	#end

#	freq_table::Matrix{Int64} = zeros(Float64, n_clust, n_clust)

#	best_perm::Vector{Int64} = zeros(Float64, n_clust)
#	for irow in 1:size(obj_graph_mcmc.neigh_graph, 1)

#		for icol_app in 1:size(obj_graph_mcmc.neigh_graph[irow], 1)

#			icol = obj_graph_mcmc.neigh_graph[irow][icol_app]
#			#println("irow=", irow, " icol=", icol, " n_clust", n_clust)
#			MH_ratio = 0.0
#			#zrow = obj_mixture_mcmc.cluster[irow]
#			#zcol = obj_mixture_mcmc.cluster[icol]

#			#obj_graph_prop.weight_mat.data[irow, icol] = rand(Normal(obj_graph_mcmc.weight_mat.data[irow, icol], amcmc_w[irow, icol].sd[1]))

#			obj_graph_prop.weight_mat.data[irow, icol] = rand(Uniform(obj_graph_mcmc.weight_mat.data[irow, icol] - 0.1, obj_graph_mcmc.weight_mat.data[irow, icol] + 0.1))
#			#obj_graph_prop.weight_mat.data[irow, icol] = obj_graph_mcmc.weight_mat.data[irow, icol]
#			obj_graph_prop.weight_mat.data[icol, irow] = obj_graph_prop.weight_mat.data[irow, icol]


#			#if rand(Uniform(0.0,1.0)) < 0.9
#			#  obj_graph_prop.weight_mat.data[irow, icol] = rand(Normal(obj_graph_mcmc.weight_mat.data[irow, icol], sd_vector[sample(1:size(sd_vector, 1)[1])]))
#			#else
#			#  obj_graph_prop.weight_mat.data[irow, icol] = rand(Uniform(0.0,1.0))
#			#end


#			#obj_graph_prop.weight_mat.data[icol, irow] = obj_graph_prop.weight_mat.data[irow, icol] 
#			#println([obj_graph_prop.weight_mat.data[irow, icol], obj_graph_mcmc.weight_mat.data[irow, icol], sd_vector[sample(1:size(sd_vector, 1)[1])]])
#			#obj_graph_prop.weight_mat.data[irow, icol] = rand(Normal(obj_graph_mcmc.weight_mat.data[irow, icol], 0.0001))
#			#obj_graph_prop.weight_mat.data[irow, icol] = obj_graph_mcmc.weight_mat.data[irow, icol]

#			if (obj_graph_prop.weight_mat.data[irow, icol] > 0) & (obj_graph_prop.weight_mat.data[irow, icol] < 1)
#				index_visited .= 0
#				update_st(obj_graph_prop, index_visited)
#				## controllo se è compatibile con la partizione esistente
#				bool_is_the_same = true

#				it_worked_zeta = update_zeta(obj_mixture_prop, obj_graph_prop)
#				#println("it_worked_zeta = ", it_worked_zeta)
#				# controllo che i divisori sono possibili
#				if n_clust > 1
#					for ik in 1:(n_clust-1)

#						node_a = obj_mixture_mcmc.miss_edge[ik, 1]
#						node_b = obj_mixture_mcmc.miss_edge[ik, 2]

#						bool_is_the_same =
#							bool_is_the_same & (
#								(node_b in obj_graph_prop.neigh_st[node_a]) ||
#								(node_a in obj_graph_prop.neigh_st[node_b])
#							)


#					end
#				end


#				if bool_is_the_same
#					if it_worked_zeta == false

#						println("zz=", obj_mixture_prop.cluster)
#						println("a=", obj_mixture_prop.miss_edge)
#						println("b=", obj_mixture_prop.sep_clust)
#						println("didn't work 2")
#					end
#					# controllo zeta
#					bool_is_the_same = randindex(obj_mixture_prop.cluster, obj_mixture_mcmc.cluster)[2] == 1

#					if bool_is_the_same == true

#						t_count = counts(obj_mixture_mcmc.cluster, obj_mixture_prop.cluster)
#						mapping_mat = Dict(i => i for i in 1:n_clust)

#						for kk in 1:n_clust

#							max_col = argmax(t_count[kk, :])
#							@assert count(>(0), t_count[kk, :]) == 1
#							mapping_mat[max_col] = kk

#						end
#						obj_mixture_prop.cluster .= getindex.(Ref(mapping_mat), obj_mixture_prop.cluster)


#					else

#						mapping_mat = matching_cluster!(best_perm, freq_table, obj_mixture_mcmc.cluster, obj_mixture_prop.cluster)
#					end

#					map_sep_clust!(mapping_mat, obj_mixture_prop.sep_clust, n_clust)


#					MH_ratio = 0.0

#					for k in 1:n_clust
#						update_which(obj_data_prop, obj_mixture_prop, k)
#						#update_which(obj_data_mcmc, obj_mixture_mcmc, k)



#						if marg == true
#							update_likelihood_marginal_to_GP(obj_data_prop,
#								obj_mixture_prop,
#								k,
#							)
#							#update_param_cluster(obj_data_mcmc, obj_mixture_mcmc, k, temperature)
#						else
#							update_likelihood_conditional_to_GP(
#								obj_data_prop,
#								obj_mixture_prop,
#								k,
#							)
#							#update_param_cluster_conditional(obj_data_mcmc, obj_mixture_mcmc, k, temperature)
#						end


#						MH_ratio += obj_data_prop.log_likelihood[k] - obj_data_mcmc.log_likelihood[k]

#					end

#					MH_ratio +=
#						compute_cohesion(
#							obj_cohesion = obj_cohesion_mcmc,
#							obj_graph = obj_graph_prop,
#							obj_mixture = obj_mixture_prop,
#							obj_data = obj_data_prop,
#						) - compute_cohesion(
#							obj_cohesion = obj_cohesion_mcmc,
#							obj_graph = obj_graph_mcmc,
#							obj_mixture = obj_mixture_mcmc,
#							obj_data = obj_data_mcmc,
#						)


#					if rand(Uniform(0.0, 1.0)) < exp(MH_ratio)
#						do_accept = true
#					else
#						do_accept = false
#					end

#					#println(MH_ratio)
#					#if irow > 1
#					#    error("dsd")
#					#end

#				else
#					do_accept = false

#				end

#			else

#				do_accept = false

#			end


#			if do_accept

#				for k in 1:obj_mixture_prop.Kmax
#					copy_from_to(obj_data_prop, obj_data_mcmc, k)
#				end
#				copy_from_to(obj_mixture_prop, obj_mixture_mcmc)
#				copy_from_to(obj_graph_prop, obj_graph_mcmc)


#			else

#				for k in 1:obj_mixture_prop.Kmax
#					copy_from_to(obj_data_mcmc, obj_data_prop, k)
#				end
#				copy_from_to(obj_mixture_mcmc, obj_mixture_prop)
#				copy_from_to(obj_graph_mcmc, obj_graph_prop)
#			end



#			### adapt
#			update_amcmc(amcmc_w[irow, icol], iterations, true, min(1.0, exp(MH_ratio)))




#		end

#	end


#	#for k in 1:n_clust

#	#	if marg == true
#	#    update_likelihood_marginal_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
#	#  else
#	#    update_likelihood_conditional_to_GP(obj_data_mcmc, obj_mixture_mcmc, k)
#	#  end
#	#end




#	return nothing
#end
