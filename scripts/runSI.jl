using ArgParse

function triu_pair_to_index(n::Int64, i::Int64, j::Int64)::UInt64
    @assert (n > 0);
    @assert (i >= 0);
    @assert (j >= 0);
    @assert (i < j);

    nux = UInt64(n)
    iux = UInt64(i)
    jux = UInt64(j)


    @assert (iux < nux);
    @assert (jux < nux);

    idx = iux * nux + jux - (((iux + 2) * (iux + 1)) // 2);
    return UInt64(idx)
end

function parse_commandline()::Dict{String,Any}
    argpv = ArgParseSettings()

    @add_arg_table argpv begin
        "--env", "-e"
            help = "Path to Environment"
        "--hdf5"
            help = "Use HDF5 interface"
            action = :store_true
        "--transpose"
            help = "Transpose input matrix"
            action = :store_true
        "--num_genes", "-n"
            help = "Number of Genes"
            arg_type = Int
            default = 0
        "--round_digits", "-r"
            help = "Rounding nearst of the digits"
            arg_type = Int
            default = nothing
        "--genes_path", "-g"
            help = "HDF5 dataset path to list of gene identifiers"
            default = "/var/gene_ids"
        "--data_path", "-d"
            help = "HDF5 dataset path to datasets"
            default = "/X"
        "input_file"
            help = "Path to input anndata/HDF5/csv file"
            required = true
        "nodes_file"
            help = "Path to output nodes hdf5 file"
            required = true
        "node_pairs_file"
            help = "Path to output node pairs hdf5 file"
            required = true
    end

    return parse_args(argpv)
end


input_args = parse_commandline()
println("Running with Input Args :: ", input_args)

dataset_file = input_args["input_file"]
nodes_file = input_args["nodes_file"]
node_pairs_file = input_args["node_pairs_file"]
data_path = input_args["data_path"]
var_path = input_args["genes_path"]
num_genes =  input_args["num_genes"]
h5_flag = input_args["hdf5"]
round_digits = input_args["round_digits"]

# if given, third argument is environment
if !isnothing(input_args["env"])
    env_name = input_args["env"]
    import Pkg
    println("Activating Environment :: ", env_name)
    Pkg.activate(env_name)
end

# import packages
using NetworkInference
using LightGraphs
using HDF5


struct NodeData
    number_of_nodes::Int64
    hist_length::Int64
    hist::Array{Float32}
    hist_dim::Array{Int32}
    hist_start::Array{Int64}
end


struct NodePairData
    number_of_pairs::Int64
    si_length::Int64
    mi::Array{Float32}
    si::Array{Float32}
    si_start::Array{Int64}
end


function build_node_data(nodes::Array{NetworkInference.Node})::NodeData
    number_of_nodes::Int64 = Int64(length(nodes))
    hist_length::Int64 = 0
    #
    # for i in 1:number_of_nodes
    #     rnode::NetworkInference.Node = nodes[i]
    #     println(
    #         rnode.label, ", ",
    #         "NOBS: ", length(rnode.binned_values), ", ",
    #         "NB: ", rnode.number_of_bins, ", ",
    #         "PROB: ", rnode.probabilities * number_of_obs
    #     )
    # end
    #
    for i in 1:number_of_nodes
        hist_length += length(nodes[i].probabilities)
    end
    #
    hstart::Int = 1
    hist::Array{Float32} = Array{Float32}(undef, hist_length)
    hist_dim::Array{Int32} = Array{Int32}(undef, number_of_nodes)
    for i in 1:number_of_nodes
        rnode::NetworkInference.Node = nodes[i]
        nlength =  length(rnode.probabilities)
        hend = hstart+nlength-1
        hist[hstart:hend] = rnode.probabilities * number_of_obs
        hstart += nlength
        hist_dim[i] = nlength
    end
    hist_start::Array{Int64} = Array{Int64}(undef, number_of_nodes)
    hstart = 0
    for i in 1:number_of_nodes
        hist_start[i] = hstart
        hstart +=  hist_dim[i]
    end
    # println("HIST     : ", hist)
    # println("HIST DIM : ", hist_dim)
    return NodeData(number_of_nodes, hist_length, hist, hist_dim, hist_start)
end

function write_nodes(node_data::NodeData, nodes_file)
    HDF5.h5open(nodes_file, "cw") do fptr
        dg = try
            fptr["data"]
        catch
            HDF5.create_group(fptr, "data")
        end
        hdm = try
            dg["hist_dim"]
        catch
            HDF5.create_dataset(dg, "hist_dim", Int32, (node_data.number_of_nodes,))
        end
        write(hdm, node_data.hist_dim)
        hds = try
            dg["hist"]
        catch
            HDF5.create_dataset(dg, "hist", Float32, (node_data.hist_length,))
        end
        write(hds, node_data.hist)
        hst = try
            dg["hist_start"]
        catch
            HDF5.create_dataset(dg, "hist_start", Int64, (node_data.number_of_nodes,))
        end
        write(hst, node_data.hist_start)
    end
end

function build_node_pairs(node_data::NodeData, node_pairs::Array{NetworkInference.NodePair})
    number_of_pairs = Int64((node_data.number_of_nodes * (node_data.number_of_nodes - 1))/2)
    println("No. of nodes      : ", node_data.number_of_nodes)
    println("No. of node_pairs : ", number_of_pairs)
    mi_values = Array{Float32}(undef, number_of_pairs)
    si_length::Int64 = 0
    si_start::Array{Int64} = Array{Int64}(undef, number_of_nodes)
    for i in 1:node_data.number_of_nodes
        si_start[i] = si_length
        for j in (i+1):node_data.number_of_nodes
            idx = triu_pair_to_index(node_data.number_of_nodes, i-1, j-1)
            mi_values[idx + 1] = node_pairs[i, j].mi
        end
        si_length += node_data.hist_dim[i] * number_of_nodes
    end
    #println("SI START : ", si_start)
    #println("MI       : ", mi_values)

    cur_si_start::Int64 = 1
    si_values = Array{Float32}(undef, si_length)
    for i in 1:node_data.number_of_nodes
        ndim = node_data.hist_dim[i]
        for j in 1:node_data.number_of_nodes
            curr_si_end = cur_si_start + ndim - 1
            if i == j
                si_values[cur_si_start:curr_si_end] .= 0.0
            else
                si_values[cur_si_start:curr_si_end] = node_pairs[j,i].si
            end
            cur_si_start = curr_si_end + 1
        end
    end
    #println("SI       : ", si_values)
    return NodePairData(number_of_pairs, si_length, mi_values, si_values, si_start)
end

function write_node_pairs(node_pairs_data::NodePairData, node_pairs_file)
    HDF5.h5open(node_pairs_file, "cw") do fptr
        dg = try
            fptr["data"]
        catch
            HDF5.create_group(fptr, "data")
        end
        hdm = try
            dg["si"]
        catch
            HDF5.create_dataset(dg, "si", Float32, (node_pairs_data.si_length,))
        end
        write(hdm, node_pairs_data.si)
        hmi = try
            dg["mi"]
        catch
            HDF5.create_dataset(dg, "mi", Float32, (node_pairs_data.number_of_pairs,))
        end
        write(hmi, node_pairs_data.mi)
        hstr = try
            dg["si_start"]
        catch
            HDF5.create_dataset(dg, "si_start", Int64, (length(node_pairs_data.si_start),))
        end
        write(hstr, node_pairs_data.si_start)
    end
end

gene_nodes = NetworkInference.get_nodes_adaptive(
    dataset_file,
    data_path=data_path,
    var_path=var_path,
    transpose_input=input_args["transpose"],
    number_of_nodes = num_genes,
    round_digits = round_digits,
    use_h5 = h5_flag,
)

number_of_nodes::Int = length(gene_nodes)
@assert number_of_nodes > 0
number_of_obs::Int = length(gene_nodes[1].binned_values)

node_pairs::Array{NetworkInference.NodePair} = NetworkInference.get_node_pairs(
    gene_nodes,
    number_of_nodes,
    "maximum_likelihood", 2
)

node_data = build_node_data(gene_nodes)
write_nodes(node_data, nodes_file)
node_pairs_data = build_node_pairs(node_data, node_pairs)
write_node_pairs(node_pairs_data, node_pairs_file)
