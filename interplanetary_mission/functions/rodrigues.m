function v_rot=rodrigues(v,u,delta)
%--------------------------------------------------------------------------
%
% Rotates a vector in a certain plane of the angle delta.
%
% PROTOTYPE:
% v_rot=rodrigues(v,u,delta)
%
% INPUT:
% v:      Starting vector
% u:      Direction normal to the rotation plane
% delta:  Angle of rotation
%
% OUTPUT:
% v_rot:  Rotated vector
%
%
% CONTRIBUTORS:
% Alberto Grazzi
% Giordano Grillo
%
%--------------------------------------------------------------------------

v_rot=v.*cos(delta)+cross(u,v).*sin(delta)+u.*(dot(u,v)*(1-cos(delta)));

end