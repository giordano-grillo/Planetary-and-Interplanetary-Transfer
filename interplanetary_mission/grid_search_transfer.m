%--------------------------------------------------------------------------
%
% This script is used to conduct a grid search in order to find the optimal
% dates for the mission departure, flyby and arrival. In this particular
% case there is a refined search, conducted after having found a first
% optimal solution. The minimum Deltav is found by using the MatLab
% function fminunc.m.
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

AU=astroConstants(2);                %[km] mean distance Earth-Sun
mu_S=astroConstants(4);              %[km^3/s^2] Sun planetary constant
mu_Me=astroConstants(11);            %[km^3/s^2] Mercury planetary constant
mu_E=astroConstants(13);             %[km^3/s^2] Earth planetary constant
mu_N=astroConstants(18);             %[km^3/s^2] Neptune planetary constant

ibody_Me=1;                          %Mercury identification number
ibody_E=3;                           %Earth identification number
ibody_N=8;                           %Neptune identification number

h_atm=400;                           %[km] Earth atmosphere altitude
R_E=astroConstants(23);              %[km] Earth mean radius

Init_date=date2mjd2000([2029, 02, 01, 00, 00, 00]); %[days]
Fin_date=date2mjd2000([2069, 02, 01, 00, 00, 00]);  %[days]

N=100;
%times to get delta_v_min_opt=25.9250
%t_dep=linspace(Init_date+365,Init_date+3*365,N);
%TOF1=linspace(8*365,10*365,N);
%t_arr=linspace(Fin_date-10*365,Fin_date,N);

%times to get delta_v_min_opt=25.9222
%t_dep=linspace(Init_date+365,Init_date+2*365,N*10);% N*10 !!!! 
%TOF1=linspace(30,365,N);
%t_arr=linspace(Fin_date-10*365,Fin_date,N);

% times to get delta_v_min_opt=25.8976
%t_dep=linspace(Init_date+365,Init_date+2*365,N);
%TOF1=linspace(30,10*365,N*10); % N*10 !!!! 
%t_arr=linspace(Fin_date-10*365,Fin_date,N);

%times to get delta_v_min_opt=25.8798
%t_dep=linspace(Init_date+7*365,Init_date+8*365,N);
%TOF1=linspace(30,365,N*10);% N*10 !!!!
%t_arr=linspace(Fin_date-2*365,Fin_date,N);

%times to get delta_v_min_opt=25.8740
t_dep=linspace(Init_date+365,Init_date+2*365,N);
TOF1=linspace(30,365,N*10);
t_arr=linspace(Fin_date-10*365,Fin_date,N);

delta_v_tot=zeros(N,N*10,N);

for i=1:N
    for j=1:N*10
        for k=1:N
            delta_v_tot(i,j,k)=get_delta_v_tot(t_dep(i),t_dep(i)+TOF1(j),t_arr(k),ibody_Me,ibody_E,ibody_N,mu_S,mu_E,R_E,h_atm);
        end
    end
end

[delta_v_min, idx]=min(delta_v_tot(:));
[i1_sol,i2_sol,i3_sol]=ind2sub(size(delta_v_tot),idx);

departure=mjd20002date(t_dep(i1_sol));
flyby=mjd20002date(t_dep(i1_sol)+TOF1(i2_sol));
arrival=mjd20002date(t_arr(i3_sol));

%Second iteration

t_dep_2=linspace(t_dep(i1_sol-1),t_dep(i1_sol+1),N);
TOF1_2=linspace(TOF1(i2_sol-1),TOF1(i2_sol+1),N*10);
t_arr_2=linspace(t_arr(i3_sol-1),t_arr(i3_sol+1),N);

delta_v_tot_2=zeros(N,N*10,N);

for i=1:N
    for j=1:N*10
        for k=1:N
            delta_v_tot_2(i,j,k)=get_delta_v_tot(t_dep_2(i),t_dep_2(i)+TOF1_2(j),t_arr_2(k),ibody_Me,ibody_E,ibody_N,mu_S,mu_E,R_E,h_atm);
        end
    end
end

[delta_v_min_2, idx_2]=min(delta_v_tot_2(:));
[i1_sol_2,i2_sol_2,i3_sol_2]=ind2sub(size(delta_v_tot_2),idx_2);

departure_2=mjd20002date(t_dep_2(i1_sol_2));
flyby_2=mjd20002date(t_dep_2(i1_sol_2)+TOF1_2(i2_sol_2));
arrival_2=mjd20002date(t_arr_2(i3_sol_2));

%Local refinement with fminunc

func=@(t) get_delta_v_tot(t(1),t(1)+t(2),t(3),ibody_Me,ibody_E,ibody_N,mu_S,mu_E,R_E,h_atm);
t0=[t_dep_2(i1_sol_2),TOF1_2(i2_sol_2),t_arr_2(i3_sol_2)];  % start from the refined-grid optimum
[tsol,delta_v_min_opt]=fminunc(func,t0);

departure_opt=mjd20002date(tsol(1));
flyby_opt=mjd20002date(tsol(1)+tsol(2));
arrival_opt=mjd20002date(tsol(3));
