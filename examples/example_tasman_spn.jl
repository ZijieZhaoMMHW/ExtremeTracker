include(joinpath(@__DIR__,"tasman_data.jl"))
root=normpath(joinpath(@__DIR__,".."))
directory=get(ENV,"MHW_TASMAN_DATA_DIR",joinpath(root,"data","tasman_sea"))
data=load_tasman_data(directory)
println("Original event: ",length(data.track.day)," days; shape=",size(data.anomaly),
    "; absolute days=",extrema(data.track.day),"; split records=",length(data.track.split_day))
for flag in 0:1
    result=run_or_load_tasman_spn(data,flag;output_dir=joinpath(root,"validation","results"),
        recompute=!("--cached" in ARGS))
    println("Daily samples: ",size(only(result.output[2])),"; normalized: ",size(result.output[3]))
end
