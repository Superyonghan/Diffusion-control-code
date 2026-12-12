function plot_results
% Read exported CSVs; match Python colors, labels, dimensions and axis limits.
c=section_config; out=fullfile(c.sectionFolder,'figure','matlab'); if ~exist(out,'dir'), mkdir(out); end
fields={'Ms','Q_star','Q_mJ'}; labels={'M_s','Q_r^*','Q_r (mJ)'};
files={'Ms','Qr','Qr_dimensional'};
for j=1:3
    fig=figure('Visible','off','Color','w','Units','inches','Position',[1 1 8 6.4]);
    ax=axes(fig,'Position',[.19 .18 .76 .76]); hold(ax,'on');
    for k=1:3
        T=readtable(fullfile(c.sectionFolder,'data','matlab',sprintf('MaT%d.csv',c.ids(k))));
        step=max(1,floor(height(T)/15));
        plot(ax,T.t_star,T.(fields{j}),'Color',c.colors(k,:),'LineStyle',c.lines{k}, ...
            'LineWidth',3.2,'Marker',c.markers{k},'MarkerIndices',1:step:height(T), ...
            'MarkerSize',9,'MarkerFaceColor','w','DisplayName',['Ma_T=' c.labels{k}]);
    end
    xlim(ax,[0 15]); xticks(ax,0:3:15);
    if j==1
        ylim(ax,[0 c.msMax]);
    else
        scale=1; if j==3, scale=1000*c.Qref_J; end
        ylim(ax,[0 c.qMax]*scale); yticks(ax,(0:c.qStep:c.qMax)*scale);
    end
    set(ax,'FontName','Times New Roman','FontSize',24,'LineWidth',2, ...
        'TickDir','in','TickLength',[.018 .018],'XMinorTick','on','YMinorTick','on', ...
        'Box','off','Color','w','XColor','k','YColor','k');
    xlabel(ax,'t^*','FontSize',30,'Interpreter','tex');
    ylabel(ax,labels{j},'FontSize',30,'Interpreter','tex');
    legend(ax,'Location','northwest','Box','off','TextColor','k','Color','w','FontSize',27,'Interpreter','tex');
    xl=xlim(ax); yl=ylim(ax);
    line(ax,xl,[yl(2) yl(2)],'Color','k','LineWidth',2,'HandleVisibility','off');
    line(ax,[xl(2) xl(2)],yl,'Color','k','LineWidth',2,'HandleVisibility','off');
    set(fig,'PaperUnits','inches','PaperPosition',[0 0 8 6.4],'PaperSize',[8 6.4]);
    print(fig,fullfile(out,[files{j} '.png']),'-dpng','-r600');
    print(fig,fullfile(out,[files{j} '.pdf']),'-dpdf','-painters');
    close(fig);
end
fprintf('%s: wrote Ms, Qr (dimensionless), Qr_dimensional figures\n',c.section);
end
