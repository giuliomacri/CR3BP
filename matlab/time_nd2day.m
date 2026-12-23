%% Convert from non-dimensinoal time to days 

function converted_time = time_nd2day(time)

T_EM = 375190.258663027/3600/24*2*pi; %27.2846 days %Russel and Lara
converted_time = T_EM * time / (2*pi);


end
