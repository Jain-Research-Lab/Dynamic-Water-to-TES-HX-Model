%% Function Description
% This is typical ODE function handle that can be used with a general
% purpose ODE solver. This computes time derivatives of all states within a
% TES model.
% 
% Input      :  x - current states
%               u - current control actions
%               d - current disturbances
%               vTES - struct of all required TES Variables
% 
% Return     :  dx - states after dt interval

%% References
% This system takes the form of x_dot(t) = Ax(t)+di, where:
% x_dot: state derivatives n by 1
% x    : all the states, n by 1
% A    : State matrix, n by n
% di   : constant (for dt seconds) disturbance matrix n by 1
%
% In addition, this function makes use of graph theory to compute the state
% matrix. Matlab has some good documentation of how graph theory works. Some
% details can be found at the following links:
% https://www.mathworks.com/help/matlab/math/directed-and-undirected-graphs.html
% https://www.mathworks.com/help/matlab/ref/digraph.html
% https://www.mathworks.com/help/matlab/ref/graph.html
%
% The formulation used here to compute A, -I*(K.*It) is basically the
% weighted laplacian of the TES. The weighted Laplacian is nothing
% but the state matrix, if one is careful to define I and It properly.
%
% A  - State matrix, as conventionally defined [W/K]
% I  - System Directed Incidense Matrix [unitless]
% It - Transpose of System Undirected Incidense Matrix [unitless]
% K  - Weight Vector, weights of all graph edges [W/K]
% M  - Mass (capacitance) vector [J/K]
%
% For more information on the Laplacian, see this answer:
% https://www.quora.com/Whats-the-intuition-behind-a-Laplacian-matrix-Im-not-so-much-interested-in-mathematical-details-or-technical-applications-Im-trying-to-grasp-what-a-laplacian-matrix-actually-represents-and-what-aspects-of-a-graph-it-makes-accessible/answer/Muni-Sreenivas-Pydi

%% General Function Information
% Original Author(s):  Darin Lin
%                      Henry Lewis
%                      Austin Nash
%                      Michael Shanks (shanks5@purdue.edu)
%
% Revision Author(s):  Demetrius Gulewicz (dgulewic@purdue.edu)
%
% Created: Summer 2021
% Last Modified: 06/04/24
%
% Version: MATLAB R2023a
% Dependencies: compute_hex_properties.m
%               compute_weight_vector.m
%               varModel.m

%% Definitions
% TES: Thermal energy storage, device filled with PCM to store lots of energy
% PCM: Phase change material, material that has a large latent heat

%% Technical Function Information
% States:
% x   % TES control volume temperatures
%
% Controls Actions:
% u   % TES Module mass flow rate [kg/s]
%
% Disturbances:
% d   % TES module mass flow rate inlet temperature [T]

function dx = TES_Model_ODE(t,x,u,d,vTES)
%% Compute Material Properties
[k_hex,cp_hex] = compute_hex_properties(x(vTES.n_hex_start:end), vTES);

%% Compute Mass Matrix [J/K]
Minv = [vTES.Minv(1:vTES.n_hex_start-1); 1./(vTES.mcp_al_composite + (vTES.m_hex_composite.*cp_hex))];

%% Compute Weight Vector [W/K]
K = compute_weight_vector(u,k_hex,vTES);

%% Compute State Matrix [W/K]
A = -vTES.I*(K.*vTES.It);
A(vTES.nx,vTES.nx) = A(vTES.nx,vTES.nx) - u*vTES.cp_water;

%% Set Heat Rate Disturbances [W]
di = [u*vTES.cp_water*d; vTES.d(2:end)];

%% Compute State Derivatives
dx = Minv.*(A*x+di);

end