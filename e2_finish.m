function e2_finish(f,out,stem)
 
for ax = findall(f,'Type','axes')'
    set(ax,'FontName','Times New Roman','FontSize',16,'LabelFontSizeMultiplier',1,...
        'TitleFontSizeMultiplier',1.08,'TickDir','out','TickLength',[.012 .012],...
        'XColor','#253747','YColor','#253747','GridColor','#8FA3B1','GridAlpha',.22,...
        'LineWidth',1.2,'Box','off','YGrid','on','XGrid','off');
    set(get(ax,'Title'),'Color','#253747');
end
set(findall(f,'Type','legend'),'Box','off','FontName','Times New Roman',...
    'TextColor','#253747','FontSize',15);
exportgraphics(f,fullfile(out,[stem '.pdf']),'ContentType','vector','BackgroundColor','white');
exportgraphics(f,fullfile(out,[stem '.png']),'Resolution',160,'BackgroundColor','white');
close(f);
end
