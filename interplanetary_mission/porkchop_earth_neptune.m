%--------------------------------------------------------------------------
%
% This script is used to find an optimal transfer between Earth and
% Neptune, thus obtaining the contour plots for this part of the mission.
%
% CONTRIBUTORS:
% Alberto Grazzi
% Giordano Grillo
%
%--------------------------------------------------------------------------
%% Initial values definition
clc
close all
clear

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'), fullfile(root, '..', 'course_toolbox'));

muS=astroConstants(4);
AU=astroConstants(2);

semi_major_axis=(1.38*AU)/2;
period=pi*sqrt(semi_major_axis^3/muS);
period_days=period/(3600*24);
%With this check on the Hohmann transfer we can verify how this is not only
%the optimal transfer both in terms of Deltav to apply and in terms of 
%orbital transfer period.

%Planets of the transfer
ibody_E=3;                                              %Earth
ibody_N=8;                                              %Neptune
N=1000;                                                 %Number of points considered 

%Times definition from date to mjd2000
Dep_init_date=date2mjd2000([2030, 09, 01, 00, 00, 00]); %[days]
Dep_fin_date=date2mjd2000([2030, 10, 01, 00, 00, 00]);  %[days]

Arr_init_date=date2mjd2000([2065, 01, 01, 00, 00, 00]); %[days]
Arr_fin_date=date2mjd2000([2065, 12, 01, 00, 00, 00]);  %[days]

t1=linspace(Dep_init_date,Dep_fin_date,N);
t2=linspace(Arr_init_date,Arr_fin_date,N);

delta_v=zeros(N);
delta_v1=zeros(N);
delta_v2=zeros(N);
t1_plot=zeros(1,N);
t2_plot=zeros(1,N);

%To plot departure windows
r1_dep_wind=zeros(N,3);
r2_arr_wind=zeros(N,3);

for i=1:N
    for j=1:N
        [delta_v1(j,i),delta_v2(j,i),~,~,~,~,~,delta_v(j,i)]=get_delta_v(t1(i),t2(j),ibody_E,ibody_N,muS);
    end
    t1_plot(i)=datenum(mjd20002date(t1(i)));
    t2_plot(i)=datenum(mjd20002date(t2(i)));
end

[delta_v_min]=min(delta_v,[],'all');
[delta_v1_min]=min(delta_v1,[],'all');
[delta_v2_min]=min(delta_v2,[],'all');

%% Contour plot of delta v
figure()
contour(t1_plot,t2_plot,delta_v2,round(delta_v2_min)+(0:0.01:2))
[C,h]=contour(t1_plot,t2_plot,delta_v2,(round(delta_v2_min):0.01:delta_v2_min+2));
caxis([round(delta_v2_min)-1 round(delta_v2_min)+3])
colorbar
h=colorbar;
title(h, 'Δv_2 [km/s]')
xlabel("Flyby date")
ylabel("Arrival date")
grid on
hold on
plot(datenum([2030,9,15,2,48,54.578624367713770]),datenum([2065,7,1,11,39,30.296671986579817]),'r.','markersize',10)

xtickangle(45)
ytickangle(45)

datetick('x','yyyy mmdd','keeplimits')
datetick('y','yyyy mm dd','keeplimits')
