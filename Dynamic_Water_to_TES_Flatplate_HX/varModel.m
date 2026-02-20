% Function/script description and use
% This class initializes all parameters in the variable class varModel
% In addition, a struct of all required variables for simulation
%
% Original Author(s): Michael Shanks (shanks5@purdue.edu)
%            
% Revision Author(s): Demetrius Gulewicz (dgulewic@purdue.edu)
%                     Pandu Dewanatha (pdewanat@purdue.edu)
%
% Created: 06/21/22
% Last Modified: 04/06/24
%
% Version: MATLAB R2023a
% Dependencies: None
%
% Example of Usage: [varTMS, vTMS]  = varModel;

%% TES Class
classdef varModel < handle
    %% TES Properties
    properties
    % SIMULATION TIMING   
        % Overall Simulation Configuration [Fundamental]
        dt;        % sample time of system solver [s]
        tf;        % final timestep of simulation [s]
        nODE;      % number of time steps returned from ODE solver for each simulation time step [count]

        % Simulation & ODE Time Vectors [Derived]
        tSIM;      % all time steps [s]
        tODE;      % time steps stored for each iteration of ODE solver [s]

        % Execution Count [Derived]
        nSIM;      % number of times that controller & ODE Solver will be executed [count]

    % TES DISCRETIZATION  
        % Vertex Count for a Single TES Module [Fundamental]
        nw;   % per module number of water control volumes in y-direction
        na;   % per module number of aluminum control volumes in y-direction
        nh;   % per module number of composite (hexadecane + aluminum) control volumes in y-direction
        dnx;  % per module number of control volumes in x-direction

        % Vertex and Edge Count for All TES Modules [Derived]
        ny;   % number of TES control volumes in y-direction
        nx;   % number of TES control volumes in x-direction
        ne;   % total number of edges in the Hybrid TMS System Graph
        ne_u; % total number of edges in the Undirected Hybrid TMS System Graph
        nv;   % total number of control volumes in TES Modules Model
        n_hex_start; % first index when composite CV starts

        % Overall System Vertex Count [Derived]
        ns;   % total number of states for Hybrid TMS System

    % MATERIAL PROPERTIES
        % Water [Fundamental]
        rho_water;  	% nominal density of water [kg/m^3]
        cp_water;       % nominal specific heat capacity of water [J/(kg*K)]
        k_water;        % nominal thermal conductivity of water [W/(m*K)]
        mu_water;       % nominal water dynamic viscosity as saturated vapor, Pa*s

        % Aluminum [Fundamental]
        rho_al;     	% nominal density of aluminum plate [kg/m^3]
        cp_al;    	    % nominal specific heat capacity of aluminum plate [J/(kg*K)]
        k_al;       	% nominal conductivity of aluminum plate [W/(m*K)]
        
        % Hexadecane [Fundamental]
        rho_hex;        % nominal density of hexadecane [kg/m^3]
        cp_hex_solid;   % nominal specific heat capacity of solid hexadecane [J/(kg*K)]
        cp_hex_liquid;  % nominal specific heat capacity of liquid hexadecane [J/(kg*K)]
        k_hex_solid;    % nominal thermal conductivity of solid hexadecane [W/(m*K)]
        k_hex_liquid;   % nominal thermal conductivity of liquid hexadecane [W/(m*K)]
        e_hex_latent; 	% specific latent heat of Hexadecane [J/kg]

        T_hex_melt;  	% nominal melting temperature of hexadecane [K]
        T_hex_solidus;  % Hexadecane solidus temperature [K]
        T_hex_liquidus; % Hexadecane liquidus temperature [K]

        dT_hex_melt;    % dT between completely solid and completely melted

    % INDIVIDUAL TES MODULE GEOMETRY     
        % Material Heights [Fundamental]
        hw;    % total height of TES Module water channel [m]
        ha;    % total height of TES Module aluminum plate [m]
        hh;    % total height of TES Module composite layer [m] 

        hf_w;  % height of fins submerged in water [m]

        % Material Lengths [Fundamental]
        Lx;    % length of the TES Module x-direction [m]
        xf_h;  % Length of a fin submerged in hexadecane [m]

        % Material Depths [Fundamental]
        b;     % depth of the TES Module z-direction [m] (treat as infinite)
        bf_w;  % depth of a fin submerged in water [m]

        % Fin Counts [Fundamental]
        nf_h;  % number of fins submerged in hexadecane per module
        nf_w;  % number of fins submerged in water per module

        % Fin Fraction
        fin_frac;  % percent of cv that is aluminum [%]

        % Control Volume Heights [Derived]
        dh_p;  % height of polycarbonate control volumes [m]
        dh_w;  % height of water control volumes [m]
        dh_a;  % height of aluminum plate control volumes [m]
        dh_h;  % height of hexadecane control volumes [m]

        % Control Volume Lengths [Derived]
        dx;    % length of control volume in the x-direction [m]
        dx_a;  % the x length in composite control volume that is aluminum [m]
        dx_h;  % the x length in composite control volume that is hexadecane [m]

        % Control Volume Depths [Derived]
        db_a;  % the z length in water control volume that is aluminum [m]
        db_w;  % the z length in water control volume that is water [m]

    % EMPIRICAL PARAMETERS
        % Phase Change Parameters
        alphaT;       % constant in front of exponent for sigmoid function
        alpha_TES;      % Heat Transfer Coefficient for TES Module Water Fins

    % TES MASS MATRIX
        % TES Modules Thermal Mass
        m_p;        % mass of polycarbonate in each polycarbonate control volume [kg]
        mcp_p;      % thermal mass of polycarbonate in each polycarbonate control volume [J/K]

        m_w;        % mass of water in each water control volume [kg]
        mcp_w;      % thermal mass of water in each water control volume [J/K]

        m_a;        % mass of aluminum in each aluminum control volume [kg]
        mcp_a;      % thermal mass of aluminum in each pure aluminum control volume [J/K]

        m_a_composite;    % mass of aluminum in composite control volume [kg]
        mcp_al_composite;  % thermal mass of aluminum in composite control volume [J/K]

        m_hex_composite;  % mass of hexadecane in a composite control volume [kg]

        % Thermal Mass Vectors
        Minv_TES;   % TES Modules Mass Matrix

    % TES STATE MATRIX
        inv_r_al_al_h;                  % nominal inverse of horizontal conduction resistance of aluminum [W/K]
        inv_r_al_al_v2;                 % nominal inverse of vertical conduction resistance of aluminum [W/K]

        r_al_composite_h;               % nominal horizontal thermal resistance of aluminum for every control volume containing hexadecane [W/K]
        inv_r_al_composite_v;           % nominal inverse of vertical thermal resistance of aluminum for every control volume containing hexadecane [W/K]    

        rTES_water_vector; % initialization of the inverse thermal resistance of water and aluminum in TES module

        I;     % Hybrid TMS System Incidence Matrix 
        It;    % Transpose of Hybrid TMS System Incidence Matrix

    % HYBRID TMS SYSTEM DISTURBANCE VECTOR
        d;     % Disturbances

    % HYBRID TMS SYSTEM GRAPH
        Gu;    % Graph of Hybrid TMS System with only undirected edges
        Gd;    % Graph of Hybrid TMS System with only directed edges
        G;     % Graph of Hybrid TMS System

        x_coords;   % x coordinate of each node in the TES graph
        y_coords;   % y coordinate of each node in the TES graph
    end
    
%% TES Methods
    methods
        %% Initialize Model Parameters
        function [varTMS, vTMS] = varModel()
            varTMS = set_simulation_timing(varTMS);
            varTMS = set_system_discretization(varTMS);
            varTMS = set_integrator_accuracy(varTMS);
            varTMS = set_material_properties(varTMS);
            varTMS = set_empirical_parameters(varTMS);
            varTMS = set_TES_module_geometry(varTMS);

            varTMS = compute_mass_matrix(varTMS);
            varTMS = compute_state_matrix(varTMS);

            varTMS = initialize_matricies(varTMS);

            vTMS = construct_TMS_struct(varTMS);
        end

        %% Set Simulation Timing
        function varTMS = set_simulation_timing(varTMS)
        % SIMULATION TIMING   
            % Overall Simulation Configuration [Fundamental]
            varTMS.dt   = 0.1;     % sample time of system solver [s]
            varTMS.tf   = 500.0;   % final timestep of simulation [s]
            
            % Simulation & ODE Time Vectors [Derived]
            varTMS.tSIM = (varTMS.dt:varTMS.dt:varTMS.tf)';      % all time steps [s]
            
            % Execution Count [Derived]
            varTMS.nSIM = length(varTMS.tSIM);      % number of times that controller & ODE Solver will be executed [count]
        end

        %% Set TES Discretization
        function varTMS = set_system_discretization(varTMS)
        % TES DISCRETIZATION     
            % Vertex Count for a Single TES Module [Fundamental]
            varTMS.nw  = 1;  % per module number of water control volumes in y-direction
            varTMS.na  = 1;  % per module number of aluminum control volumes in y-direction
            varTMS.nh  = 4;  % per module number of composite (hexadecane + aluminum) control volumes in y-direction
            varTMS.nx  = 3;  % per module number of control volumes in x-direction
    
            % Vertex and Edge Count for All TES Modules [Derived]
            varTMS.ny = (varTMS.nh + varTMS.nw + varTMS.na);   % number of TES control volumes in y-direction
            varTMS.nv = varTMS.ny * varTMS.nx;   % total number of control volumes in TES Modules Model
    
            % Overall System Vertex Count [Derived]
            varTMS.ns = varTMS.nv;   % total number of states for Hybrid TMS System
            varTMS.n_hex_start = (varTMS.nw+varTMS.na)*varTMS.nx + 1;
        end

        % Set Integrator Accuracy
        function varTMS = set_integrator_accuracy(varTMS)
            % ODE Integrator
            varTMS.nODE = 10;      % number of time steps returned from ODE solver for each simulation time step [count]
            varTMS.tODE = linspace(0,varTMS.dt,varTMS.nODE);      % time steps stored for each iteration of ODE solver [s]
        end

        %% Set Material Properties
        function varTMS = set_material_properties(varTMS)
        % MATERIAL PROPERTIES      
            % Water [Fundamental]
            varTMS.rho_water = 998.2;  	 % nominal density of water [kg/m^3]
            varTMS.cp_water = 4185.6;    % nominal specific heat capacity of water [J/(kg*K)]
            varTMS.k_water = 0.6;        % nominal thermal conductivity of water [W/(m*K)]
            varTMS.mu_water = 1.2228e-5; % nominal water dynamic viscosity as saturated vapor, Pa*s
    
            % Aluminum [Fundamental]
            varTMS.rho_al = 2700;     	% nominal density of aluminum plate [kg/m^3]
            varTMS.cp_al = 896;    	    % nominal specific heat capacity of aluminum plate [J/(kg*K)]
            varTMS.k_al = 167;       	% nominal conductivity of aluminum plate [W/(m*K)]
            
            % Hexadecane [Fundamental]
            varTMS.rho_hex = 806;           % nominal density of hexadecane [kg/m^3]
            varTMS.cp_hex_solid = 1900;     % nominal specific heat capacity of solid hexadecane [J/(kg*K)]
            varTMS.cp_hex_liquid = 2210;    % nominal specific heat capacity of liquid hexadecane [J/(kg*K)]
            varTMS.k_hex_solid = 0.336;     % nominal thermal conductivity of solid hexadecane [W/(m*K)]
            varTMS.k_hex_liquid = 0.1406;   % nominal thermal conductivity of liquid hexadecane [W/(m*K)]
            varTMS.e_hex_latent = 236890;   % specific latent heat of Hexadecane [J/kg]
    
            varTMS.T_hex_melt = 273.15 + 16.3;  	% nominal melting temperature of hexadecane [K]
            varTMS.T_hex_liquidus = 273.15 + 17.9;  % Hexadecane liquidus temperature [K]
            varTMS.T_hex_solidus = 273.15 + 14.7;   % Hexadecane solidus temperature [K]

            varTMS.dT_hex_melt = 10; % dT between completely solid and completely melted [K]
        end

        %% Set Empirical Parameters
        function varTMS = set_empirical_parameters(varTMS)
            % Phase change function parameters    
            varTMS.alphaT  = 1;        % parameter to modify sigmoid function for hexadecane [K] 

            % Convection Coeffients for Hybrid TMS
            varTMS.alpha_TES = 7500.*ones(varTMS.nw*varTMS.nx,1);
        end

        %% Set TES Module Geometry
        function varTMS = set_TES_module_geometry(varTMS)
        % TES MODULE GEOMETRY    
            % Material Heights [Fundamental]
            varTMS.hw = 0.0015;    % total height of TES Module water channel [m]
            varTMS.ha = 0.001;     % total height of TES Module aluminum plate [m]
            varTMS.hh = 0.0068;    % total height of TES Module composite layer [m]  
    
            varTMS.hf_w = 0.001;  % height of fins submerged in water [m]
            
            % Material Lengths [Fundamental]
            varTMS.Lx = 0.15;       % length of the TES Module x-direction [m]
            varTMS.xf_h = 0.00032;  % length of fins submerged in hexadecane [m]
    
            % Material Depths [Fundamental]
            varTMS.b = 0.1171;     % depth of the TES Module z-direction [m] (treat as infinite)
            varTMS.bf_w = 0.0005;  % depth of a fin submerged in water [m]
    
            % Fin Counts [Fundamental]
            varTMS.nf_h = 75; % number of fins submerged in hexadecane per module
            varTMS.nf_w = 78; % number of fins submerged in water per module

            % Fin Fraction [Derived]
            varTMS.fin_frac = 0.16;  % percent of cv that is aluminum [%]
    
            % Control Volume Heights [Derived]
            varTMS.dh_w = varTMS.hw/varTMS.nw;  % height of water control volumes [m]
            varTMS.dh_a = varTMS.ha/varTMS.na;  % height of aluminum plate control volumes [m]
            varTMS.dh_h = varTMS.hh/varTMS.nh;  % height of composite control volumes [m]
    
            % Control Volume Lengths [Derived]
            varTMS.dx = varTMS.Lx/varTMS.nx;    % length of control volume in the x-direction [m]
            varTMS.dx_a = (varTMS.nf_h*varTMS.xf_h)/varTMS.nx;  % the x length in composite control volume that is aluminum [m]
            varTMS.dx_h = varTMS.dx - varTMS.dx_a;  % the x length in composite control volume that is hexadecane [m]
            
            % Control Volume Depths [Derived]
            varTMS.db_a = varTMS.nf_w*varTMS.bf_w;  % the z length in water control volume that is aluminum [m]
            varTMS.db_w = varTMS.b - varTMS.db_a;   % the z length in water control volume that is water [m]
        end
        
        %% Compute Hybrid System Mass Matrix
        function varTMS = compute_mass_matrix(varTMS)
        % THERMAL MASS            
            % Water Control Volume Thermal Mass
            varTMS.m_w   = varTMS.rho_water*varTMS.dx*varTMS.b*varTMS.hw;
            varTMS.mcp_w = varTMS.cp_water*varTMS.m_w;
            
            % Aluminum Control Volume Thermal Mass
            varTMS.m_a   = varTMS.rho_al*varTMS.dx*varTMS.b*varTMS.ha;
            varTMS.mcp_a = varTMS.cp_al*varTMS.m_a;
            
            % Aluminum and Hexadecane Control Volume Thermal Mass
            varTMS.m_a_composite = varTMS.rho_al*varTMS.dx_a*varTMS.b*varTMS.dh_h;
            varTMS.mcp_al_composite = varTMS.cp_al*varTMS.m_a_composite;

            varTMS.m_hex_composite = varTMS.rho_hex*varTMS.dx_h*varTMS.b*varTMS.dh_h;

            % TES Module Control Volume Inverse of Thermal Mass
            varTMS.Minv_TES = 1./([varTMS.mcp_w*ones(varTMS.nx*varTMS.nw,1); varTMS.mcp_a*ones(varTMS.nx*varTMS.na,1); varTMS.mcp_al_composite*ones(varTMS.nx*varTMS.nh,1)]);
        end
        
        %% Compute Hybrid System State Matrix
        function varTMS = compute_state_matrix(varTMS)
        % Compute Constant Thermal Resistances for Hybrid TMS System
            varTMS.inv_r_al_al_h           = (ones(varTMS.na*(varTMS.nx-1),1)*varTMS.k_al*varTMS.dh_a*varTMS.b)/varTMS.dx;   % nominal inverse of horizontal conduction resistance of aluminum [W/K]
            varTMS.inv_r_al_al_v2          = (varTMS.k_al*varTMS.dx*varTMS.b)/varTMS.dh_a;   % nominal inverse of vertical conduction resistance of aluminum [W/K]

            varTMS.r_al_composite_h        = varTMS.dx_a/(varTMS.k_al*varTMS.b*varTMS.dh_h); % horizontal thermal resistance of aluminum for every control volume containing hexadecane [W/K]
            varTMS.inv_r_al_composite_v    = (2*varTMS.k_al*varTMS.b*varTMS.dx_a)/varTMS.dh_h; % inverse of vertical thermal resistance of aluminum for every control volume containing hexadecane [W/K]     

        % Compute graph & relevant matrix I (Incidence)
            varTMS = construct_TMS_graph(varTMS);
        end

        %% Initialize Matricies
        function varTMS = initialize_matricies(varTMS)
            varTMS.d = zeros(varTMS.nv,1);
            varTMS.rTES_water_vector = ones(1,varTMS.nw*(varTMS.nx-1));
        end

        %% Construct TMS Structure
        function vTMS = construct_TMS_struct(varTMS)
            % Overall System Matricies
            vTMS.d = varTMS.d;
            vTMS.Minv = varTMS.Minv_TES;
            vTMS.I = varTMS.I;
            vTMS.It = varTMS.It;

            % Hexadecane Material Properties
            vTMS.rho_hex = varTMS.rho_hex;
            vTMS.T_hex_melt = varTMS.T_hex_melt;
            vTMS.k_hex_liquid = varTMS.k_hex_liquid;
            vTMS.k_hex_solid = varTMS.k_hex_solid;
            vTMS.cp_hex_solid = varTMS.cp_hex_solid;
            vTMS.cp_hex_liquid = varTMS.cp_hex_liquid;
            vTMS.e_hex_latent = varTMS.e_hex_latent;
            vTMS.alphaT = varTMS.alphaT;
            vTMS.dT_hex_melt = varTMS.dT_hex_melt;
            vTMS.fin_frac = varTMS.fin_frac;

            % Aluminum Material Properties
            vTMS.cp_al = varTMS.cp_al;
            vTMS.rho_al = varTMS.rho_al;

            % TES Module Discretization
            vTMS.dx_h = varTMS.dx_h;
            vTMS.dh_h = varTMS.dh_h;
            vTMS.b = varTMS.b;
            vTMS.dx = varTMS.dx;

            % TES Module Parameters
            vTMS.alpha_TES = varTMS.alpha_TES;

            % mass matrix
            vTMS.mcp_al_composite = varTMS.mcp_al_composite;
            vTMS.m_hex_composite = varTMS.m_hex_composite;

            % indexing
            vTMS.n_hex_start = varTMS.n_hex_start;
            vTMS.nx = varTMS.nx;
            vTMS.nh = varTMS.nh;
            vTMS.ns = varTMS.ns;
            vTMS.nv = varTMS.nv;

            % properties
            vTMS.cp_water = varTMS.cp_water;

            % resistance
            vTMS.inv_r_al_al_h           = varTMS.inv_r_al_al_h;   % nominal inverse of horizontal conduction resistance of aluminum [W/K]
            vTMS.inv_r_al_al_v2          = varTMS.inv_r_al_al_v2;   % nominal inverse of vertical conduction resistance of aluminum [W/K]

            vTMS.r_al_composite_h        = varTMS.r_al_composite_h; % horizontal thermal resistance of aluminum for every control volume containing hexadecane [W/K]
            vTMS.inv_r_al_composite_v    = varTMS.inv_r_al_composite_v; % inverse of vertical thermal resistance of aluminum for every control volume containing hexadecane [W/K]     
            vTMS.rTES_water_vector       = varTMS.rTES_water_vector;

            % timing
            vTMS.dt = varTMS.dt;
        end

        %% Compute System Graph Matrices
        function varTMS = construct_TMS_graph(varTMS)
            % Extract Simulation Discretization
            y = varTMS.ny;
            x = varTMS.nx;
            w = varTMS.nw;
            a = varTMS.na;
            c = varTMS.nh;
            v = varTMS.nv;

            % Construct Node Matricies
                % numbered list of all TES water nodes
                water_nodes = 1:(x*w);
                water_nodes_2 = reshape(water_nodes,[x,w]);
                
                % numbered list of all TES aluminum nodes
                al_nodes = water_nodes(end)+1:water_nodes(end)+(x*a);
                al_nodes_2 = reshape(al_nodes,[x,a]);
            
                % numbered list of all TES composite nodes
                composite_nodes = al_nodes(end)+1:al_nodes(end)+(x*c);
                composite_nodes_2 = reshape(composite_nodes,[x,c]);
            
            % Construct TES Horizontal Undirected Edges
                % ordered pairs of horizontal alumiunum to alumiunum edges
                al_nodes_h1 = al_nodes_2(1:end-1,:);
                al_nodes_h2 = al_nodes_2(2:end,:);
            
                % ordered pairs of horizontal composite to composite edges
                composite_nodes_h1 = composite_nodes_2(1:end-1,:);
                composite_nodes_h2 = composite_nodes_2(2:end,:);
            
            % Construct TES Vertical Undirected Edges
                % ordered pairs of vertical water to aluminum edges
                water_al_edges_v1 = water_nodes_2(:,end);
                water_al_edges_v2 = al_nodes_2(:,1);
            
                % ordered pairs of vertical aluminum to composite edges
                al_composite_edges_v1 = al_nodes_2(:,end);
                al_composite_edges_v2 = composite_nodes_2(:,1);
            
                % ordered pairs of vertical aluminum to composite edges
                composite_edges_v1 = composite_nodes_2(:,1:end-1);
                composite_edges_v2 = composite_nodes_2(:,2:end);

            % Construct Non-Hybrid TMS Directed Edges;
                water_nodes_h1 = [water_nodes_2(1:end-1)];
                water_nodes_h2 = [water_nodes_2(2:end)];
            
            % Constuct Undirected System Graph
                tu = [al_nodes_h1(:); composite_nodes_h1(:); water_al_edges_v1(:); al_composite_edges_v1(:); composite_edges_v1(:)];
                su = [al_nodes_h2(:); composite_nodes_h2(:); water_al_edges_v2(:); al_composite_edges_v2(:); composite_edges_v2(:)];
            
                varTMS.Gu = graph(tu,su);

            % Construct Directed System Graph
                td = [water_nodes_h1];
                sd = [water_nodes_h2];

                varTMS.Gd = graph(td,sd);

            % Construct System Graph
                t = [tu; su; td];
                s = [su; tu; sd];

                varTMS.G = digraph(t,s);
                varTMS.ne = length([tu;td]);
                varTMS.ne_u = length(tu);
            
            % Reorder System Matrices to be in the desired order
                I_temp = incidence(varTMS.G);            
                edges = findedge(varTMS.G,t,s);
                varTMS.I = zeros(v,varTMS.ne);
            
                for i = 1:varTMS.ne+varTMS.ne_u
                    varTMS.I(:,i) = I_temp(:,edges(i));
                end

                varTMS.I = [varTMS.I(:,1:varTMS.ne_u) varTMS.I(:,2*varTMS.ne_u+1:end)];

                % Pre-Compute Directed Transpose
                I_directed = varTMS.I;
                I_directed(:,varTMS.ne_u+1:end) = min(I_directed(:,varTMS.ne_u+1:end),0);
                varTMS.It = I_directed';

                varTMS.x_coords = repmat(1:x,1,y);
                varTMS.y_coords = repmat(1:y,x,1);
                varTMS.y_coords = varTMS.y_coords(:)';

                % figure(420)
                % plot(varTMS.G,"XData",varTMS.x_coords,"YData",varTMS.y_coords);
        end
    end
end