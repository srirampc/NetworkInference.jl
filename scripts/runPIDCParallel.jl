using ArgParse

function parse_commandline()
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
        "--context", "-c"
            help = "Context to Apply : One of 'pidc', 'clr' or 'puc'. Note: Any other option defaults to pidc."
            default = "pidc"
        "input_file"
            help = "Path to input anndata/HDF5/csv file"
            required = true
        "output_file"
            help = "Path to output csv file"
            required = true
    end

    return parse_args(argpv)
end

input_args = parse_commandline()
println("Running with Input Args :: ", input_args)

dataset_file = input_args["input_file"]
output_file = input_args["output_file"]
data_path = input_args["data_path"]
var_path = input_args["genes_path"]
num_genes =  input_args["num_genes"]
h5_flag = input_args["hdf5"]
env_name = input_args["env"]
round_digits = input_args["round_digits"]
r_context = input_args["context"]

@everywhere env_name = $env_name
@everywhere dataset_file = $dataset_file
@everywhere output_file = $output_file
@everywhere data_path = $data_path
@everywhere var_path = $var_path
@everywhere num_genes = $num_genes
@everywhere h5_flag = $h5_flag 
@everywhere round_digits = $round_digits 
@everywhere r_context = $r_context 

# if given, third argument is environment
if !isnothing(env_name)
    println("Activating Environment :: ", env_name)
    @everywhere begin
        import Pkg
        Pkg.activate(env_name)
    end
end
# import packages
import NetworkInference
import LightGraphs

# load input file
if h5_flag
    println("Loading HDF5 dataset :: ", dataset_file,
            " w. ", num_genes, " genes." )
    println("Bulding nodes...")
    genes = @time NetworkInference.get_h5_nodes(dataset_file,
                                                data_path=data_path,
                                                var_path=var_path,
                                                transpose_input=input_args["transpose"],
                                                number_of_nodes=num_genes,
                                                round_digits=round_digits);
elseif endswith(dataset_file, ".h5ad")
    println("Loading Anndata dataset :: ", dataset_file,
            " w. ", num_genes, " genes." )
    println("Bulding nodes...")
    genes = @time NetworkInference.get_h5ad_nodes(dataset_file,
                                                  number_of_nodes=num_genes,
                                                  round_digits=round_digits);
else
    println("Loading csv dataset :: ", dataset_file)
    println("Bulding nodes...")
    genes = @time NetworkInference.get_nodes(dataset_file,
                                             round_digits=round_digits);
end
 
# generate network
println("Building Network h5ad dataset :: ", dataset_file)

if r_context == "puc"
    println("Setting PUC as Network Inference")
    algorithm = NetworkInference.PUCNetworkInference()
elseif r_context == "clr"
    println("Setting CLR as Network Inference")
    algorithm = NetworkInference.CLRNetworkInference()
else
    println("Setting PIDC as Network Inference")
    algorithm = NetworkInference.PIDCNetworkInference()
end
println("Running Network...")
network = @time NetworkInference.InferredNetwork(algorithm, genes);
println("... Network Construction Compeleted.")
 

# write output file 
println("Writing Network to file :: ", output_file)
NetworkInference.write_network_file(output_file, network);
