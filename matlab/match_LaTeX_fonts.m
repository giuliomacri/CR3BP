%% Adjust Figure to match LaTeX font!
% width and margin and size should corrected depending on the LaTeX document!
% this is for \documentclass[12pt]{book} with \usepackage[a4paper,margin=1in]{geometry}

function match_LaTeX_fonts(fig, AR, textwidth)

if nargin >= 2
    if length(AR) == 1
        AR(2) = 1;
    end
end

if nargin <= 2
    textwidth = 1;  %the coefficient before \textwidth
    scale = 1.5;  %scale factor
else 
    scale = 1.5 / textwidth;
end


correction = 44/48; %correction factor to match the font size in latex document (trial and error)
width = 8.268; margin = 1; fontsize = 12*scale*correction;
set(fig, 'Units', 'inches')
old_pos = get(fig, 'OuterPosition');
pos(1) = 6;
pos(2) = 2.5;
pos(3) = textwidth*scale*(width - 2*margin);    % set width to \textwidth = 8.5-2 inches

if nargin <= 1
    pos(4) = (pos(3) * (old_pos(4)/old_pos(3))); % set height to match aspect ratio
else
    pos(4) = pos(3) * AR(2)/AR(1); % user defined aspect ratio
end

set(fig, 'OuterPosition', pos);
set(findall(gcf,'-property','FontSize'),'FontSize',fontsize)
set(gcf, 'Color', 'w'); %white background
