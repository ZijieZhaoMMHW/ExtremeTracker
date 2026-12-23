nanmean(v) = begin
    s=0.0; n=0
    for x in v
        if !isnan(x); s+=x; n+=1; end
    end
    n==0 ? NaN : s/n
end
