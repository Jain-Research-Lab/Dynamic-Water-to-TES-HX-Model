%% Function Description
% This function compute the weights of all edges in the TES graph.
%
% Input      :  u - current control actions
%               k_hex - thermal conductivity of all hexadecane nodes
%               vTMS - struct of all required TES Variables
% 
% Return     :  K - weight vector, weights of all graph edges

%% References
% The weights of the TES graph is nothing but the inverse of the
% thermal resistance between all connected nodes of the graph. Recall that
% thermal resistance is defined as qR = T, whereas the typical formulation
% for the system equations is M*dT/dt = Ax (assuming no disurbances). In
% this case, q = M*dT/dt, T = x. Therefore, A is the inverse of R. The weight
% vector K is a column vector composed of the fundamental numbers used to
% compute A, and are the same units are A. Therefore, the K vector is
% nothing but the inverse of the thermal resistance between connected nodes.
 
%% Definitions
% TES: Thermal energy storage, device filled with PCM to store lots of energy
% PCM: Phase change material, material that has a large latent heat

%% Technical Function Information
% The weight vector is ordered in a particular way. If you look at the code
% below, there are 6 weight categories, and the weight vector must conform
% to this order. For the categories describing the TES Module control
% volumes, these are vectors.

%% General Function Information
% Original Author(s): Demetrius Gulewicz (dgulewic@purdue.edu)
%
% Created: Fall 2023
% Last Modified: 04/06/24
%
% Version: MATLAB R2023a
% Dependencies: varModel

function K = compute_weight_vector(u,k_hex,vTES)
    k_hex = reshape(k_hex,[vTES.nx,vTES.nh]);

    % horizontal conduction resistance of hexadecane for every control volume containing hexadecane [W/K]
    r_hex_composite_h = (vTES.dx_h)./(2*k_hex*vTES.dh_h*vTES.b);

    % inverse of vertical conduction resistance of hexadecane for every control volume containing hexadecane [W/K]
    inv_r_hex_composite_v = (2*k_hex*vTES.dx_h*vTES.b)./(vTES.dh_h);

    % inverse of vertical convection resistance of every water control volume interface [W/K]
    inv_r_water_v = vTES.alpha_TES*vTES.dx*vTES.b;

    % nominal inverse of horizontal thermal resistance of aluminum node to aluminum node [W/K]
    r1 = vTES.inv_r_al_al_h;

    % inverse of horizontal conduction resistance from composite node to composite node [W/K]
    r2 = (vTES.r_al_composite_h + r_hex_composite_h(1:end-1,:) + r_hex_composite_h(2:end,:)).^(-1);

    % inverse of vertical thermal resistance from water node to aluminum node [W/K]
    r3 = ((1/(2*vTES.inv_r_al_al_v2)) + (1./inv_r_water_v)).^(-1);

    % inverse of vertical thermal resistance from aluminum node to composite node [W/K]
    r4 = ((1/(2*vTES.inv_r_al_al_v2)) + ((inv_r_hex_composite_v(:,1) + vTES.inv_r_al_composite_v).^(-1))).^(-1);

    % inverse of vertical thermal resistance from composite node to composite node [W/K]
    r5 = ((vTES.inv_r_al_composite_v + inv_r_hex_composite_v(:,1:end-1)).^(-1) + (vTES.inv_r_al_composite_v + inv_r_hex_composite_v(:,2:end)).^(-1)).^(-1);

    % inverse of mass transfer resistance between TES and TES [W/K]
    r6 = (u.*vTES.cp_water.*vTES.rTES_water_vector)';

    % Build Weight Matrix
    K = [r1; r2(:); r3; r4(:); r5(:); r6(:)];
end