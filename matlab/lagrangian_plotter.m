function [] = lagrangian_plotter(mu,L)


load_config;

Re = config.r1 / config.d;
Rm = config.r2 / config.d;
primary_label = config.label1;
secondary_label = config.label2;


%Rm = 1738/384400; Re = 6371/384400; % Moon/Earth radii in normalized units
% if nargin <= 2
%     Rm = 1738/384400; 
%     Re = 6371/384400; % Moon/Earth radii in normalized units
%     primary_label = "Earth";
%     secondary_label = "Moon";
% else
%     Re = radii_dist(2) / radii_dist(3);
%     Rm = radii_dist(2) / radii_dist(3);
%     primary_label = labels{1};
%     secondary_label = labels{2};
% end


%% Plot of Lagrangian Points
figure(1)
f = @(x) -x + (1-mu)*(x+mu)/(norm(x+mu))^3 + (mu)*(x-1+mu)/(norm(x-1+mu))^3;

% Guess from Introduction to Celestial Mechanics (Moulton) p. 253
L_guess(1) = (1-mu) - ( (mu/3)^(1/3) - (1/3)*(mu/3)^(2/3));
L_guess(2) = (1-mu) + ( (mu/3)^(1/3) + (1/3)*(mu/3)^(2/3));
L_guess(3) = (1-mu) -2 + ( 7/12 * mu + (23*49)/(12^4) * mu^3);


L1 = [fzero(f,L_guess(1)),0]; 
L2 = [fzero(f,L_guess(2)),0];
L3 = [fzero(f,L_guess(3)),0];
L4 = [0.5 - mu,   0.5*sqrt(3)];
L5 = [0.5 - mu, - 0.5*sqrt(3)];
P1 = [-mu,0,0];
P2 = [1-mu,0,0];


[X,Y,Z] = sphere(20); 
Xm = X * Rm + P2(1); Ym = Y * Rm + P2(2); Zm = Z * Rm + P2(3);
Xe = X * Re + P1(1); Ye = Y * Re + P1(2); Ze = Z * Re + P1(3);


if L == 1

    %L1
    hold on
    pL = plot3(L1(1),L1(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L1(1)+.002,L1(2)+.002,.002, '$L_1$','interpreter', 'latex')

    %L2
    %hold on
    pL = plot3(L2(1),L2(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L2(1)+.002,L2(2)+.002,.002, '$L_2$','interpreter', 'latex')

    %Moon
    text(P2(1)+.004,P2(2)+.004,.004,secondary_label,'interpreter', 'latex')
    surf(Xm,Ym,Zm);

elseif L == 2

    %L2
    hold on
    pL = plot3(L2(1),L2(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L2(1)+.002,L2(2)+.002,.002, '$L_2$','interpreter', 'latex')

    %L1
    pL = plot3(L1(1),L1(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L1(1)+.002,L1(2)+.002,.002, '$L_1$','interpreter', 'latex')

    %Moon
    text(P2(1)+.004,P2(2)+.004,.004,secondary_label,'interpreter', 'latex')
    surf(Xm,Ym,Zm);

elseif L == 3

    %L3
    hold on
    pL = plot3(L3(1),L3(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(-0.980826276878471,0.018361294077792,0.00400000018999, '$L_3$','interpreter', 'latex')

    %Earth
    text(0.036834095774765,0.00067687908349,0.019999999552965,primary_label,'interpreter', 'latex')
    surf(Xe,Ye,Ze);

elseif L == 0

    %L3
    hold on
    pL = plot3(L3(1),L3(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(-0.980826276878471,0.018361294077792,0.00400000018999, '$L_3$','interpreter', 'latex')

    %Earth
    text(0.036834095774765,0.00067687908349,0.019999999552965,primary_label,'interpreter', 'latex')
    surf(Xe,Ye,Ze)%,'FaceColor',[0 0 0]);

    %L1
    pL = plot3(L1(1),L1(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L1(1)+.002,L1(2)+.002,.002, '$L_1$','interpreter', 'latex')

    %L2
    pL = plot3(L2(1),L2(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L2(1)+.002,L2(2)+.002,.002, '$L_2$','interpreter', 'latex')

    %Moon
    text(P2(1)+.004,P2(2)+.004,.004,secondary_label,'interpreter', 'latex')
    surf(Xm,Ym,Zm)%,'FaceColor',[0 0 0]);

    %L4
    pL = plot3(L4(1),L4(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L4(1)+.002,L4(2)+.002,.002, '$L_4$','interpreter', 'latex')
    %L5
    pL = plot3(L5(1),L5(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L5(1)+.002,L5(2)+.002,.002, '$L_5$','interpreter', 'latex')

elseif L == 0.1

    %L3
    hold on
    pL = plot3(L3(1),L3(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(-0.980826276878471,0.018361294077792,0.00400000018999, '$L_3$','interpreter', 'latex')

    %Earth
    text(0.036834095774765,0.00067687908349,0.019999999552965,primary_label,'interpreter', 'latex')
    surf(Xe,Ye,Ze)%,'FaceColor',[0 0 0]);

    %L1
    pL = plot3(L1(1),L1(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L1(1)+.002,L1(2)+.002,.002, '$L_1$','interpreter', 'latex')

    %L2
    pL = plot3(L2(1),L2(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L2(1)+.002,L2(2)+.002,.002, '$L_2$','interpreter', 'latex')

    %Moon
    text(P2(1)+.004,P2(2)+.004,.004,secondary_label,'interpreter', 'latex')
    surf(Xm,Ym,Zm)%,'FaceColor',[0 0 0]);

    %L4
    pL = plot3(L4(1),L4(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L4(1)+.002,L4(2)+.002,.002, '$L_4$','interpreter', 'latex')
    %L5
    pL = plot3(L5(1),L5(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L5(1)+.002,L5(2)+.002,.002, '$L_5$','interpreter', 'latex')

    % Plot lines
    line([L4(1),P1(1)],[L4(2),P1(2)],'Color','k')
    line([L4(1),P2(1)],[L4(2),P2(2)],'Color','k')
    line([L5(1),P1(1)],[L5(2),P1(2)],'Color','k')
    line([L5(1),P2(1)],[L5(2),P2(2)],'Color','k')
    line([L3(1),L2(1)],[0,0],'Color','k')

% Plot only L1,L2,L3 Earth and Moon
elseif L == 123

    %L3
    hold on
    pL = plot3(L3(1),L3(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(-0.980826276878471,0.018361294077792,0.00400000018999, '$L_3$','interpreter', 'latex')

    %Earth
    text(0.036834095774765,0.00067687908349,0.019999999552965,primary_label,'interpreter', 'latex')
    surf(Xe,Ye,Ze)%,'FaceColor',[0 0 0]);

    %L1
    pL = plot3(L1(1),L1(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L1(1)+.002,L1(2)+.002,.002, '$L_1$','interpreter', 'latex')

    %L2
    pL = plot3(L2(1),L2(2),0,'ko'); pL.MarkerFaceColor = [0 0 0]; pL.MarkerSize = 3;
    text(L2(1)+.002,L2(2)+.002,.002, '$L_2$','interpreter', 'latex')

    %Moon
    text(P2(1)+.004,P2(2)+.004,.004,secondary_label,'interpreter', 'latex')
    surf(Xm,Ym,Zm)%,'FaceColor',[0 0 0]);

%same as 123 but markers are red and larger
elseif L == 123.1
    color = 'r';
    sz = 3;

    %L3
    hold on
    pL = plot3(L3(1),L3(2),0,'ro'); pL.MarkerFaceColor = color; pL.MarkerSize = sz;
    text(-0.980826276878471,0.018361294077792,0.00400000018999, '$L_3$','interpreter', 'latex')

    %Earth
    text(0.036834095774765,0.00067687908349,0.019999999552965,primary_label,'interpreter', 'latex')
    surf(Xe,Ye,Ze)%,'FaceColor',[0 0 0]);

    %L1
    pL = plot3(L1(1),L1(2),0,'ro'); pL.MarkerFaceColor = color; pL.MarkerSize = sz;
    text(L1(1)+.002,L1(2)+.002,.002, '$L_1$','interpreter', 'latex')

    %L2
    pL = plot3(L2(1),L2(2),0,'ro'); pL.MarkerFaceColor = color; pL.MarkerSize = sz;
    text(L2(1)+.002,L2(2)+.002,.002, '$L_2$','interpreter', 'latex')

    %Moon
    text(P2(1)+.004,P2(2)+.004,.004,secondary_label,'interpreter', 'latex')
    surf(Xm,Ym,Zm)%,'FaceColor',[0 0 0]);

elseif L == 12345.1
    color = 'r';
    sz = 3;

    %L3
    hold on
    pL = plot3(L3(1),L3(2),0,'ro'); pL.MarkerFaceColor = color; pL.MarkerSize = sz;
    text(-0.980826276878471,0.018361294077792,0.00400000018999, '$L_3$','interpreter', 'latex')

    %Earth
    text(0.036834095774765,0.00067687908349,0.019999999552965,primary_label,'interpreter', 'latex')
    surf(Xe,Ye,Ze)%,'FaceColor',[0 0 0]);

    %L1
    pL = plot3(L1(1),L1(2),0,'ro'); pL.MarkerFaceColor = color; pL.MarkerSize = sz;
    text(L1(1)+.002,L1(2)+.002,.002, '$L_1$','interpreter', 'latex')

    %L2
    pL = plot3(L2(1),L2(2),0,'ro'); pL.MarkerFaceColor = color; pL.MarkerSize = sz;
    text(L2(1)+.002,L2(2)+.002,.002, '$L_2$','interpreter', 'latex')

    %Moon
    text(P2(1)+.004,P2(2)+.004,.004,secondary_label,'interpreter', 'latex')
    surf(Xm,Ym,Zm)%,'FaceColor',[0 0 0]);

    %L4
    pL = plot3(L4(1),L4(2),0,'ro'); pL.MarkerFaceColor = color; pL.MarkerSize = sz;
    text(L4(1)+.002,L4(2)+.002,.002, '$L_4$','interpreter', 'latex')
    %L5
    pL = plot3(L5(1),L5(2),0,'ro'); pL.MarkerFaceColor = color; pL.MarkerSize = sz;
    text(L5(1)+.002,L5(2)+.002,.002, '$L_5$','interpreter', 'latex')
end

daspect([1 1 1])
pbaspect([1 1 1])

xlabel('$x$','interpreter', 'latex');
ylabel('$y$','interpreter', 'latex');
zlabel('$z$','interpreter', 'latex');

%% set font size
match_LaTeX_fonts(gcf)

end
