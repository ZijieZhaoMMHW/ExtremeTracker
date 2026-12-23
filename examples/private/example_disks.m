function example_disks(x,y,fields,labels,limits,unit)
% Plot the polar coordinates returned by spn. Gray denotes missing samples.
ax=example_axes(2,3,1120,785,true);
theta=linspace(0,2*pi,181);
for r=1:2
    for c=1:3
        axes(ax(r,c));
        z=fields{r}(:,:,2*c-1);
        disk=fill(cos(theta),sin(theta),[.8 .8 .8],'EdgeColor','none');
        hold on
        surf(x,y,ones(size(z)),'CData',z,'EdgeColor','none',...
            'FaceAlpha','flat','AlphaData',double(isfinite(z)),'AlphaDataMapping','none');
        view(2); axis equal; axis([-1.04 1.04 -1.04 1.04]); grid off; caxis(limits);
        plot3(disk.XData,disk.YData,2*ones(size(disk.XData)),'k','LineWidth',1.1);
        xticks(-1:1); yticks(-1:1);
        if r==1, xticklabels({}); else, xlabel('x / disk radius'); end
        if c==1, ylabel('y / disk radius'); else, yticklabels({}); end
        example_panel(gca,3*(r-1)+c,sprintf('%s, t = %g',labels{r},(c-1)/2));
    end
end
example_scale(ax,unit);
end
