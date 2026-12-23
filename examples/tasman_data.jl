using MHWTracking, MAT, SHA

"""Read the original Tasman Sea MAT data without transposing or changing days."""
function load_tasman_data(directory)
    tracks=load_matlab_tracks(joinpath(directory,"tracks_tas.mat"))
    coordinates=matread(joinpath(directory,"lonlat_used.mat"))
    lon=vec(coordinates["lon_used"]); lat=vec(coordinates["lat_used"])
    anomaly=matread(joinpath(directory,"data_anom.mat"))["data_anom"]
    length(tracks)==1 || error("This example expects the single supplied Tasman Sea event")
    track=only(tracks)
    size(anomaly)==(length(lon),length(lat),maximum(track.day)-minimum(track.day)+1) ||
        throw(DimensionMismatch("anomaly must cover the absolute track-day span starting at its first day"))
    for (xs,ys) in zip(track.xloc,track.yloc)
        all(x->isinteger(x) && 1<=x<=length(lon),xs) || error("Invalid longitude indices")
        all(y->isinteger(y) && 1<=y<=length(lat),ys) || error("Invalid latitude indices")
    end
    (tracks=tracks,track=track,lon=lon,lat=lat,anomaly=anomaly,directory=directory)
end

function tasman_fingerprint(directory)
    root=normpath(joinpath(@__DIR__,".."))
    files=[joinpath(directory,name) for name in ("tracks_tas.mat","lonlat_used.mat","data_anom.mat")]
    append!(files,[joinpath(root,"src",name) for name in sort(readdir(joinpath(root,"src"))) if endswith(name,".jl")])
    for (dir,_,names) in walkdir(joinpath(root,"functions"))
        append!(files,[joinpath(dir,n) for n in sort(names) if endswith(n,".jl")])
    end
    push!(files,@__FILE__)
    bytes2hex(sha256(join([open(io->bytes2hex(sha256(io)),path) for path in files],"\n")))
end

"""Reuse only actual Julia outputs whose input/code SHA256 fingerprint matches."""
function run_or_load_tasman_spn(data,flag;output_dir,recompute=false)
    mkpath(output_dir)
    path=joinpath(output_dir,"julia_tasman_spn_$flag.mat")
    fingerprint=tasman_fingerprint(data.directory)
    if !recompute && isfile(path)
        f=matread(path)
        if get(f,"fingerprint",nothing)==fingerprint
            radius=f["radius"] isa Number ? [f["radius"]] : vec(f["radius"])
            output=(radius,[f["snapshots"]],reshape(f["normalized"],100,100,5,1,1),f["xunit"],f["yunit"])
            return (output=output,seconds=Float64(f["seconds"]),cached=true,fingerprint=fingerprint)
        end
    end
    println("Computing full 230-day spn, norm_flag=",flag); flush(stdout)
    measured=@timed spn(data.tracks,data.lon,data.lat,data.anomaly,flag)
    radius,snapshots,normalized,x,y=measured.value
    matwrite(path,Dict("radius"=>radius,"snapshots"=>only(snapshots),"normalized"=>normalized,
        "xunit"=>x,"yunit"=>y,"seconds"=>measured.time,"fingerprint"=>fingerprint,
        "flag"=>flag,"julia_version"=>string(VERSION)))
    println("Completed flag=",flag,"; seconds=",measured.time,"; radius_km=",only(radius)); flush(stdout)
    (output=measured.value,seconds=measured.time,cached=false,fingerprint=fingerprint)
end
