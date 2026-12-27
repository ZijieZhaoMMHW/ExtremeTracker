using MHWTracking, Random, MAT
rng=MersenneTwister(463091)
d=Dict{String,Any}()
function build_rotated_cases(rng,d)
    # Rotated tile pair meeting along a line, with longitude crossing 180.
    h=LinearIndices((8,8,2))
    edges=[(h[8,j,1],h[9-k,1,2]) for j in 1:8 for k in max(1,j-1):min(8,j+1)]
    shared=[(h[8,j,1],h[9-j,1,2]) for j in 1:8]
    E=reduce(vcat,permutedims.(collect.(edges)))
    S=reduce(vcat,permutedims.(collect.(shared)))
    x=zeros(8,8,2);y=copy(x)
    for i=1:8,j=1:8
        x[i,j,1]=171.5+i; y[i,j,1]=40+j
        x[i,j,2]=-180.5+j; y[i,j,2]=40+(9-i)
    end
    d["edges"]=E;d["shared"]=S;d["xc"]=x;d["yc"]=y
    for k in 1:48
        nz=k<=8 ? 1 : 3
        a=rand(rng,8,8,2,nz,7).< (.06+mod(k,5)*.035)
        k%5==0 && fill!(view(a,:,:,:,:,4),false)
        k==47 && fill!(a,false)
        k==48 && fill!(a,true)
        n=k%3==1 ? 2 : 1
        r=k%2==0 ? .3 : .5
        tr,info=track_mhw_4d_overlap_llc(a,E;xc=x,yc=y,shared_edges=S,min_voxels=n,min_duration=1,overlap_ratio=r)
        d["mask$k"]=UInt8.(a)
        d["out$k"]=labels(tr,size(a))
        d["daily$k"]=info.daily
    end
end
build_rotated_cases(rng,d)
out=joinpath(@__DIR__,"results","overlap_rotated.mat")
mkpath(dirname(out))
matwrite(out,d;compress=true)
println("48 synthetic rotated-grid cases, splits ",sum(sum(d["daily$i"][:,4]) for i=1:48)," merges ",sum(sum(d["daily$i"][:,5]) for i=1:48))
