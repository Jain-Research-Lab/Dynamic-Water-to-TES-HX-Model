%% Load Parameter Sets
[varTES, vTES]  = varModel;    % define TES variable class

%% Load Experimental Data
load TES_Data.mat              % Example Dataset

%% Model Definition
fsim  = @TES_Model_ODE;        % state function
fout  = @compute_SOC;          % output function

%% Simulation Timing 
tSIM = varTES.tSIM;	           % all simulation time steps (s)
tODE = varTES.tODE;	           % all simulation time steps (s)
k    = varTES.nSIM;            % number of simulation times steps

%% Control History
mTES = TES_Data.mTES;          % Fluid mass flow rate into the TES

%% Boundary Conditions
Tin = TES_Data.Tin;            % Fluid inlet temperature to the TES

%% Initial Conditions
x0 = TES_Data.x0;     % All initial states
u0 = mTES(1);         % Initial inlet fluid mass flow rate into the TES
d0 = Tin(1);          % Initial fluid inlet temperature into the TES

%% Variable Count
ns    = varTES.ns;    % total number of states in Hybrid TMS Model
nu    = 1;            % total number of control actions in Hybrid TMS Model
ny    = 2;            % total number of outputs for MPC Control
nSIM = varTES.nSIM;   % length of time, all time steps [count]

%% Initialize Tracking Variables
x_ODE23 = zeros(nSIM,ns);  % All states computed in simulation
y_ODE23 = zeros(nSIM,ny);  % All outputs computed in simulation
t_ODE23 = zeros(nSIM,1);   % All timing for SIM function execution
dx_ALL = zeros(nSIM,ns);   % All state derivatives

%% Configure ODE Solver
optionsODE = odeset('MaxStep',0.5, 'RelTol',1e-9, 'AbsTol',1e-9);

%% Do Open Loop Simulation
for k = 1:k
    % get state, control and disturbance
    x = x0;
    u = mTES(k);
    d = Tin(k);

    % propagate dynamics using ode solver good for moderately stiff systems
    tic;
    [~,x1] = ode23(fsim,tODE,x,optionsODE,u,d,vTES);
    x_ODE23(k,:) = x1(end,:);
    x0 = x1(end,:)';
    t_ODE23(k) = toc;

    % compute outputs
    dx_ALL(k,:) = TES_Model_ODE(1, x, u, d, vTES);
    PTES = u*varTES.cp_water*(d(1)-x_ODE23(k,varTES.nx));
    SOC = fout(x_ODE23(k,vTES.n_hex_start:end),vTES);
    y_ODE23(k,:) = [SOC; PTES];
end

%% Package Output
% model definition
data_MODEL.model = varTES;
data_MODEL.optionsODE = optionsODE;

% simulation input
data_MODEL.time = tSIM; % simulation time
data_MODEL.u = mTES; % system controls
data_MODEL.d = Tin; % system disturbances
data_MODEL.dx = dx_ALL; % simulation derivatives

% simulation output
data_MODEL.x_ODE23 = x_ODE23; % system states
data_MODEL.y_ODE23 = y_ODE23; % system outputs
data_MODEL.t_ODE23 = t_ODE23; % integrator timing

save("data_MODEL.mat","data_MODEL")