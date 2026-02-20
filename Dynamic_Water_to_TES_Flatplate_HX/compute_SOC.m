%% Function Description
% This function calculates the mean SOC of a TES device.
% 
% Parameters :  x - TES composite control volume temperature vector [K]
%               vTMS - struct of all required TES Variables
% 
% Return     :  SOC - averaged SOC of a TES module

%% References
% This function approximates the  fraction as a sigmoid function. From
% this, the state of charge is computed. More details may be found in the 
% % paper published by JRL named:
% Design and Validation of a State-Dependent Riccati Equation Filter for 
% State of Charge Estimation in a Latent Thermal Storage Device

%% General Function Information
% Original Author(s): Unknown
%
% Revision Author(s): Demetrius Gulewicz (dgulewic@purdue.edu)
%
% Created: Fall 2021
% Last Modified: 04/06/24
%
% Version: MATLAB R2023a
% Dependencies: varModel

%% Technical Function Information
% x: The temperature are ordered as follows:
% Temperature left to right, bottom to top;
% Left: water inlet side of TES Module
% Right: water outlet side of TES Module
% Bottom: the edges closest to the water in the TES Modules
% Top: the edges furthest from the water in the TES Modules

function SOC = compute_SOC(x,vTMS)
    % parameters
    alphaT = vTMS.alphaT; % parameter to modify sigmoid function for hexadecane [K] 
    Tmelt = vTMS.T_hex_melt; % nominal melting temperature of hexadecane [K]
    Lf_pcm = vTMS.e_hex_latent; % specific latent heat of Hexadecane [J/kg]
    cp_spcm = vTMS.cp_hex_solid; % nominal specific heat capacity of solid hexadecane [J/(kg*K)]
    cp_lpcm = vTMS.cp_hex_liquid; % nominal specific heat capacity of liquid hexadecane [J/(kg*K)]
    rho_pcm = vTMS.rho_hex; % nominal density of hexadecane [kg/m^3]
    cp_metal = vTMS.cp_al; % nominal specific heat capacity of aluminum plate [J/(kg*K)]
    rho_metal = vTMS.rho_al; % nominal density of aluminum plate [kg/m^3]
    fin_frac = vTMS.fin_frac; % percent of cv that is aluminum [%]
    Rho_node = rho_metal*fin_frac + rho_pcm*(1-fin_frac);
    Tmin = Tmelt - (0.5*vTMS.dT_hex_melt); % temperature at fully solidified [K]
    Tmax = Tmelt + (0.5*vTMS.dT_hex_melt); % temperature at fully melted [K]
    
    % compute enthalpy at fully solidified and fully melted [kJ/kg]
    qmin = ( cp_spcm.*(Tmin-Tmelt) + (cp_lpcm - cp_spcm)./alphaT .* log(1 + exp(alphaT.*(Tmin-Tmelt))) + Lf_pcm./2.*tanh(alphaT./2.*(Tmin-Tmelt)) ) .* fin_frac .* rho_pcm./Rho_node + cp_metal.*(Tmin-Tmelt) .* (1 - fin_frac) .* rho_metal./Rho_node;
    qmax = ( cp_spcm.*(Tmax-Tmelt) + (cp_lpcm - cp_spcm)./alphaT .* log(1 + exp(alphaT.*(Tmax-Tmelt))) + Lf_pcm./2.*tanh(alphaT./2.*(Tmax-Tmelt)) ) .* fin_frac .* rho_pcm./Rho_node + cp_metal.*(Tmax-Tmelt) .* (1 - fin_frac) .* rho_metal./Rho_node;

    % compute specific enthalpy [kJ/kg]
    q = ( cp_spcm.*(x-Tmelt) + ((cp_lpcm - cp_spcm)./alphaT).*log((1 + exp(alphaT.*(x-Tmelt)))/2) + (Lf_pcm./2).*tanh((alphaT./2).*(x-Tmelt)) ) .* fin_frac .* rho_pcm./Rho_node + cp_metal.*(x-Tmelt) .* (1 - fin_frac) .* rho_metal./Rho_node;
    
    % compute SOC by taking mean of all cv
    SOC = mean((q - qmax) ./ (qmin - qmax));
end