function out = example_audit(show_plot)
% Compare ownership before filtering with the retained Pacific footprints.
if nargin<1, show_plot=true; end
p=example_pacific(false);
a=p.audit;
retained=reshape(sum(sum(p.byDay>0,1),2),[],1);
removed=a(:,1)-retained;
assert(all(a(:,1)==a(:,2)) && ~any(any(a(:,3:6))));
assert(all(removed>=0) && sum(removed)==61);
out=struct('audit',a,'retained',retained,'removed',removed);
if show_plot
    ax=example_axes(1,2,1140,425,false,98);
    axes(ax(1)); plot(a(:,1),'LineWidth',2.3); grid on
    ylabel('Grid cells'); example_panel(gca,1,'Assigned before filtering');
    axes(ax(2)); bar(removed,1,'FaceColor',[.85 .325 .098]); grid on
    ylabel('Grid cells'); example_panel(gca,2,'Removed by duration');
    for k=1:2
        set(ax(k),'XLim',[.5 61.5],'XTick',[1 16 32 47 61],...
            'XTickLabel',{'1 May','16 May','1 Jun','16 Jun','30 Jun'});
    end
end
end
