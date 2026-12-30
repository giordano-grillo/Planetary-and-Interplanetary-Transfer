function delta_v_ga_norm = get_delta_v_ga(v2t1,v1t2,v2,mu_2,R_2,h_atm)
%--------------------------------------------------------------------------
%
% This function evaluates the delta velocity of the powered gravity assist,
% provided at the perigee of the orbit to achieve a certain absolute velocity.
%
% PROTOTYPE:
% delta_v_ga_norm = get_delta_v_ga(v2t1,v1t2,v2,mu_2,R_2,h_atm)
%
% INPUTS: 
% v2t1 = Final velocity of first Lambert arc                     [km/s]
% v1t2 = Initial velocity of second Lambert arc                  [km/s]
% mu_2 = Flyby planet planetary constant                         [km^3/s^2]
% R_2 = Flyby planet mean radius                                 [km]
% h_atm = Atmosphere altitude of flyby planet                    [km]
%
% OUTPUT:
% delta_v_ga_norm = Magnitude of the Delta velocity given 
%                   by the gravity assist                        [km/s]
%
% CONTRIBUTORS:
% Alberto Grazzi
% Giordano Grillo
%
%--------------------------------------------------------------------------

v_inf_minus=v2t1-v2;  %[km/s]relative infinite velocity wrt flyby planet before ga
v_inf_plus=v1t2-v2;   %[km/s] relative infinite velocity wrt flyby planet after ga

delta=acos(dot(v_inf_minus,v_inf_plus)/(norm(v_inf_minus)*norm(v_inf_plus)));

fun_check=(asin(1/(1+(((R_2+h_atm)*dot(v_inf_minus,v_inf_minus))/mu_2)))...
          +asin(1/(1+(((R_2+h_atm)*dot(v_inf_plus,v_inf_plus))/mu_2)))-delta);

if fun_check<=0
    delta_v_ga_norm=NaN;
else
    fun= @(x) (asin(1./(1+((x.*dot(v_inf_minus,v_inf_minus))./mu_2)))...
        +asin(1./(1+((x.*dot(v_inf_plus,v_inf_plus))./mu_2)))-delta);

    r_p=fzero(fun,R_2+h_atm);  %[km] pericenter radius trajectory around flyby planet

    %[km/s] velocity at pericenter before ga
    v_p_minus=sqrt(2*(norm(v_inf_minus)^2/2+(mu_2/r_p)));

    %[km/s] velocity at pericenter after ga
    v_p_plus=sqrt(2*(norm(v_inf_plus)^2/2+(mu_2/r_p)));

    %Finding delta velocity of ga while checking if r_p is admissible
    delta_v_ga=v_p_plus-v_p_minus;
    
    if r_p > (R_2+h_atm)
        delta_v_ga_norm=norm(delta_v_ga);
    else
        delta_v_ga_norm=NaN;
    end
end


