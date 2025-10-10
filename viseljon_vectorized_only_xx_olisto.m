%% 3D Conservative Stokes / Marker in cell / plastic iterations
% VisoElastoPlasic approach
% by Jonas, March/April 2012
clear all; 

addpath('SOURCE_FILES')                        % FUNCTIONS
mkdir OUTPUT

create_output       = 50;
create_breakpoint   = 50;

brutus              = 0;
Temperature         = 0;
Powerlaw            = 0;
Surface_diffusion   = 1;
Beam_function       = 1;

if brutus == 0
    clf;
    load Colormaps;
end

% Length of model
Lx   =   150e3;
Ly   =   25e3;

% number of nodes
nx      =    1501;
ny      =     251;
p_node  =    1499;   % between 3 and nx-2

% markers per node
mx  =   3;
my  =   3;

        % Phase    Visc       EModul    Dens     Phi     PhiW      Coh         CohW      lamb      Hr       Ta       Tb     cp      Temp       kk       n       Q       
ROCKS= [    1      1e17        1e11        1       0       1       1e20        1e20        0        0        0        0    3e6       273      200       1       0   ;   % AIR
            2      1e17        1e11      1e3       0       1       1e20        1e20        0        0        0        0    3e3       273      200       1       0   ;   % WATER

            3    1.0e25        1e11     2500      30      30        1e5         1e5      0.9        0        0        0    1e3       273      2.5     1.0   154e3   ;   % Weak Detachment
            4    1.0e25        1e11     2500      30      30        1e5         1e5      0.95       0        0        0    1e3       273      2.5     1.0   154e3   ;   % Wedge rock
            5    1.0e25        1e11     2500      30      30        5e6         1e5      0.7        0        0        0    1e3       273      2.5     1.0   154e3   ;   % Wedge rock
            6    1.0e25        1e11     2500      30      30        5e6         1e5      0.7        0        0        0    1e3       273      2.5     1.0   154e3   ;   % Middle detachment
            
            7    1.0e23        1e11     2500      30      30       1e10        1e10      0.4        0        0        0    1e3       273      2.5     1.0   154e3   ;   % New sediment1
            8    1.0e25        1e11     2500      30      30        5e6         1e5      0.7        0        0        0    1e3       273      2.5     1.0   154e3   ;   % Wedge rock
            9    1.0e25        1e11     2500      30      30        5e6         1e5      0.7        0        0        0    1e3       273      2.5     1.0   154e3   ;   % Wedge rock
           10    1.0e25        1e11     2700      30      30        2e7         1e5      0.0        0        0        0    1e3       273      2.5     1.0   154e3   ;   % New sediment2
           11    1.0e25        1e11     2500      30      30        1e6         1e5      0.4        0        0        0    1e3       273      2.5     1.0   154e3   ;   % New sediment3
           12    1.0e25        1e11     2500      30      30        1e6         1e5      0.4        0        0        0    1e3       273      2.5     1.0   154e3   ;   % New sediment4
           13    1.0e18        1e11     2500      30      30        1e5         1e5      0.4        0        0        0    1e3       273      2.5     1.0   154e3   ;   % Olistostrom !!!
           14    1.0e25        1e11     2500      30      30        1e6         1e5      0.4        0        0        0    1e3       273      2.5     1.0   154e3   ;   % New sediment2
           15    1.2e16        1e11     2500      30      30        1e7         1e5      0.0     2e-7     2e-5   45e-13    1e3       273      2.5     2.4   212e3   ;   % New sediment3
           16    1.2e16        1e11     2500      10      10        1e5         1e5      0.0     2e-7     2e-5   45e-13    1e3       273      2.5     2.4   212e3   ];   % New sediment4

           
Phase   =   ROCKS(:,1)';
eta     =   ROCKS(:,2)';
mu      =   ROCKS(:,3)';
rho     =   ROCKS(:,4)';
phi     =   ROCKS(:,5)';
phi_w   =   ROCKS(:,6)';
C       =   ROCKS(:,7)';
C_w     =   ROCKS(:,8)';
lambda  =   ROCKS(:,9)';
if Temperature == 1
    hr  =   ROCKS(:,10)';
    ta  =   ROCKS(:,11)';
    tb  =   ROCKS(:,12)';
    cp  =   ROCKS(:,13)';
    T   =   ROCKS(:,14)';
    kk  =   ROCKS(:,15)';
end
if Powerlaw == 1
    n   =   ROCKS(:,16);
    Q   =   ROCKS(:,17);
end

variable_lambda=0;      % 1: initial lambda; 2: equalized whole column; 3: equalized top 4 km
lambda_bottom=0.9;
lambda_increase=0.01;

% Geometry      Phase       x-min       x-max      y-min       y-max
SETUP   =   [   1           0           Lx             0          Ly      ;
                5        00e3           Lx        10.0e3      14.7e3      ;
                3        00e3           Lx        14.7e3      15.0e3      ;   
                4        00e3           Lx        12.4e3      12.7e3      ;
                7        00e3           Lx        15.0e3      25.0e3      ];

% Plastic weakeing thresholds
w_1 = 0.0;
w_2 = 1.0;

% Parameters
gravity_y       =   9.81;
gravity_x       =   0.0;
SecYear         =   3600*24*365.25;

% Surface process
SedimentationStyle  =   5;          % 1 = sed and ero || 2 = only sed || 3 = only ero || 4 = linear below sealevel || 5 = erosion above sea level, sedimenation below
SurfaceCoeff        =  [1e-7 1e-6];   % Coefficient for [SEDIMENTATION EROSION] FOR DIFFERENT SURFACE PROCESSES, OTHERWISE ONLY ONE COEFFICIENT
SurfaceBC_left      =   -1;       % For free slip: -1
SurfaceBC_right     =   10000;       % For free slip: -1
Surface_dt          =   1;         % makes surface process every xx timestep
time_old            =   0;
SediMarker          =  [8 9];       % Marker type for sedimentation
ErosMarker          =   1;          % Marker type for erosion
SedChange           =   1e6;        % Marker change for sedimentation in years
WaterLevel          =   7000;          % If WaterLevel == 0 it is switched off !!
surface_nodes       =   5;          % Times x nodes along surface
surface_init        =   10000;
surface_x           =   [0:(Lx/(nx-1))/surface_nodes:Lx];
surface_y           =   [5000*ones(1,500) 5000:10/4:10000 10000*ones(1,1000*5)];
surface_smoother    =   5;

if Beam_function==1
    % elastic beam
    BeamCoeff           =   3e23;       % D = E / (12(1-v^2)) * h^3
    BeamBC_left         =   -1;       % For free slip: -1 / For no slip: 0
    BeamBC_right        =   0;        % For free slip: -1 / For no slip: 0
    beam_nodes          =   5;        % Times x nodes along surface
    beam_init           =   15000;
    beam_x              =   [0:(Lx/(nx-1))/beam_nodes:Lx];
    beam_y              =   beam_init.*ones(size(beam_x));
    beam_smoother       =   5;
    RockDensity         =   2500;
end

% Cutoff viscosities
eta_max = 1e24;
eta_min = 1e17;

if Temperature==1
    % Temperature boundary conditions
    A_thick     =   07.0e3; % Thickness of sticky-air
    C_thick     =   18.0e3; % Thickness of Crust
    L_thick     =   18.0e3; % Thickness of Lithosphere
    Moho_temp   =   550;  % Temperature at Moho in ?C
    L_A_temp    =   550; % Temperature at Lithosphere/Asthenosphere boundary in ?C
    M_grad      =   0.5;  % Temperature gradient in Mantle (background)
    Pert_beg    =   0e3;
    Pert_end    =   1e3;
    Pert_add    =   0e3; % km difference for Lithosphere/Asthenosphere depth
    top_T       =   273;
    Ext_T       =   1;
    if Ext_T == 1
        bottom_T    =   550+273;
    else
        bottom_T    =   3.4065;
    end
    shear_heat  =   0;
    ra_heat     =   0;
    adiab_heat  =   0;
    TPdep_dens  =   0;
end

% Velocity boundary conditions

%   L T T T T T T T T T T T RR      T T T T T T T T T T T T T   
%   L                       RR      L                       R
%   L      x-velocity       RR      L      y-velocity       R
%   L                       RR      L                       R
%   L                       RR      B B B B B B B B B B B B B
%   L B B B B B B B B B B B RR      B B B B B B B B B B B B B


BC_left_init     =  [zeros(1,149) -0.01 -0.02*ones(1,102)];  % IN TOTAL HAVE TO BE ny+1 ENTRIES
BC_right_init    = -0.020;
BC_top_init      = -0.020*14850/150000;
BC_bottom_init   = -0.02;
bound            = {'freeslip','noslip','velocity','external','mixed'};
top_BC           = bound(1);
bottom_BC        = bound(3);
left_BC          = bound(2);
right_BC         = bound(1);
% left_mix         = -ones(1,ny-2);
% right_mix        = -ones(1,ny-2);
% left_mix(1:110)  = 1;
% right_mix(1:110) = 1;
% top_mix          = ones(1,nx-2);
bottom_mix       = 0;
Ext_BC           = 0.995;

% Inversion
inversion = [30e6 37.5e6 37.5e6 310e6];     % Time in Ma for velocity inversion

% Incoming marker type
mark_top    = 1;
mark_bottom = 16;

%=============================================
% Initialize matrices and coordinates
initialize_beg;
%=============================================

% Initial marker pattern
pattern_marker  =   [ 5 ];     % Types of markers with pattern (check marker phases !!!!)
pattern_type    =   {'horizontal','vertical','kaki'};   % Stripes or kaki
pattern_type    =   pattern_type(1);
pattern_xdim    =   0.5e3;    % thickness of vertical stripes
pattern_ydim    =   0.5e3;    % thickness of horizontal stripes

%=============================================
% Initialize phase and temperature distribution of marker 
marker_distribution;
%=============================================

% Initial time and iteration setup
time        = 0;
t_beg       = 1;
dt_value    = 0.25;          % threshold value for maximal timestep, 0.1 = 10% movement of dx or dy
Ddt         = 1000*SecYear;  % Initial timestep to pre-stress
short_dt    = 1000*SecYear;  % Short initial timestep
dt_max      = 1000*SecYear;  % Timestep
n_short_dt  = 10;            % Number of short initial timesteps
miniter     = 2;             % minimal number of iterations
maxiter     = 10;             % maximal number of iterations
error       = 1;             % 1 = Error 1 (average nodal velocity change); 2 = Error 2 (largest nodal velocity change)
vel_res     = 1e-14;         % sum(velocity) change fot iter break
strain_rate_smoother = 0.87;

% Load breakpoint file if necessary

if exist(char('Breakpoint.mat'))
    load Breakpoint.mat
    t_beg    = timestep+1;
end


%=========================== START TIME LOOP ==========================
%======================================================================

for timestep = t_beg:1
    tic

    dt=dt_max;
    if timestep <= n_short_dt
        dt = short_dt;  
    end
    
    velocity_inversion;

    
    for niter = 1:maxiter

        fprintf('Timestep: %d\n', timestep);
        fprintf('Iteration: %d\n', niter);
        
        %=============================================
        % Reload old values and initialize matrices
        initialize_iter;
        %=============================================
        
        %=============================================
        % Calculate power-law and brittle viscosities
        viscosity_calculation;
        %=============================================
        
        %=============================================
        % Fill nodal values from marker information
        marker_to_nodes; % dispatched loops, better for desktop
        toc, fprintf('for updating nodal values!\n'); 
        %=============================================   
        
        if Temperature == 1            
            % Boundary conditions to interpolated T
            % Upper BC
            Temp((ny+1)+1:(ny+1):(nx-1)*(ny+1)+1)   =   top_T*2 - Temp((ny+1)+2:(ny+1):(nx-1)*(ny+1)+2);
            % Lower BC
            if Ext_T == 1
                Temp(2*(ny+1):(ny+1):(nx)*(ny+1))       =   bottom_T'*2 - Temp(2*(ny)+1:(ny+1):(nx)*(ny+1)-1);
            else
                Temp(2*(ny+1):(ny+1):(nx)*(ny+1))       =   bottom_T + Ext_T * Temp(2*(ny)+1:(ny+1):(nx)*(ny+1)-1);
            end
            % Left BC
            Temp(1:ny+1)                            =   Temp(ny+2:2*(ny+1));
            % Right BC
            Temp(nx*(ny+1)+1:(nx+1)*(ny+1))         =   Temp((nx-1)*(ny+1)+1:(nx)*(ny+1));
        end
        
        %=====================================================
        
        %=============================================
        % Fill and solve matrix for stokes
        stokes_direct_solver;
        toc, fprintf('for solving the matrix!\n')
        %=============================================
        
        Vx    =   S(1:(ny+1)*(nx+1));
        Vy    =   S(1+(ny+1)*(nx+1):2*(ny+1)*(nx+1));
        P     =   S(2*(ny+1)*(nx+1)+1:end).*kcont;
        
        Vx2d    =   reshape(Vx,ny+1,nx+1);
        Vy2d    =   reshape(Vy,ny+1,nx+1);
        P2d     =   reshape(P,ny+1,nx+1);
                
        %======================================================================
        % redistributing S
        
        %   1--6--11--16
        %   |  |  |    |
        %   2--7--12--17
        %   |  |  |    |
        %   3--8--13--18
        %   |  |  |    |
        %   4--9--14--19
        %   |  |  |    |
        %   5-10--15--20
        
        Vx2d_s   =   (Vx2d(1:end-1,1:end-1)+Vx2d(2:end,1:end-1))./2;
        Vy2d_s   =   (Vy2d(1:end-1,1:end-1)+Vy2d(1:end-1,2:end))./2;
        P2d_p    =   P2d;
        %     T2dn     =   T2d;
        
        % define optimal timestep
        Ddt = dt;
        
        Vx_max  =   max(max(abs(Vx2d_s)));
        Vy_max  =   max(max(abs(Vy2d_s)));
        
        if dt_value*dx/Vx_max < Ddt
            Ddt  =   dt_value*dx/Vx_max;
        end
        if dt_value*dy/Vy_max < Ddt
            Ddt  =   dt_value*dy/Vy_max;
        end
                
        %=============================================
        % Calculating strain rates and stresses
        strain_rate_stress_calculation;
        toc, fprintf('for strain/stress calculation and interpolation to markers!\n');
             fprintf('========= Ddt = %d years =============================\n',Ddt/SecYear);
        %=============================================
        
        fprintf('========= Min Pressure = %d MPa ===========================\n',min(P)/1e6);
        fprintf('========= Max Pressure = %d MPa ===========================\n',max(P)/1e6);
   
        %=============================================
        % Calculating strain rates and stresses
        vel_res_calculation;
        if timestep>1
            fprintf('========= VELOCITY ERROR %d = %d =========\n\n',error,iterations(error,niter+maxiter*(timestep-1)));
        end
        %=============================================

        % Plotting if running on desktop
        if brutus==0 && timestep>1
            E2nd_s_2d   =   reshape(E2nd_s,ny+1,nx+1);
            eta_s_2d    =   reshape(eta_s,ny+1,nx+1);
            strain_2d   =   reshape(strain,ny+1,nx+1);
            lambda_s_2d   =   reshape(lambda_s,ny+1,nx+1);
            
            figure(1), clf
            colormap jet
            
            subplot(321)
            pcolor(x_Vx(1:end-1),y_Vy(1:end-1),log10(E2nd_s_2d(1:end-1,1:end-1))), caxis([-18 -12])
            shading interp
            colorbar
            axis image, axis ij
            title('E2nd [1/s]')
            
            subplot(322)
            pcolor(x_Vx(1:end-1),y_Vy(1:end-1),log10(eta_s_2d(1:end-1,1:end-1))), caxis(log10([eta_min eta_max]))
            shading interp
            colorbar
            axis image, axis ij
            title(['\eta_{s} [Pa.s] ',    num2str(Ddt/SecYear)])
            drawnow

            subplot(323)
            pcolor(x_Vx(1:end-1),y_Vy(1:end-1),(lambda_s_2d(1:end-1,1:end-1)))
            shading interp
            colorbar
            axis image, axis ij
            title(['Lambda [-] ',    num2str(Ddt/SecYear)])
            drawnow
            
            subplot(324)
            pcolor(x_Vx(1:end-1),y_Vy(1:end-1),(T2nd_s_2d(1:end-1,1:end-1)))
            shading interp
            colorbar
            axis image, axis ij
            title(['\tau_{s} [Pa] ',    num2str(Ddt/SecYear)])
            drawnow

            subplot(325)
            pcolor(x_Vx(1:end-1),y_Vy(1:end-1),Vx2d_s*SecYear)
            shading interp
            colorbar
            axis image, axis ij
            title(['V_{x} [m/s] ',    num2str(Ddt/SecYear)])
            drawnow

            subplot(326)
            pcolor(x_Vx(1:end-1),y_Vy(1:end-1),Vy2d_s*SecYear)
            shading interp
            colorbar
            axis image, axis ij
            title(['V_{y} [m/s] ',    num2str(Ddt/SecYear)])
            drawnow

            
            figure(444)
            subplot(211), semilogy((niter-1)/maxiter+(timestep-1),iterations(1,niter+maxiter*(timestep-1)),'ko'), hold on
            title('Error 1: with sticky-air')
            subplot(212), semilogy((niter-1)/maxiter+(timestep-1),iterations(2,niter+maxiter*(timestep-1)),'ko'), hold on
            title('Error 2: with sticky-air')
        end
        
        % Exiting the iteration loop
        if (niter>=miniter && iterations(error,niter+maxiter*(timestep-1))<vel_res) || timestep==1
            break;
        end
    end

    %==========================================================================
    dt = Ddt;
    
    % Calculating plastic strain
    strainm(ind_plast) = strainm(ind_plast) + E2ndm(ind_plast)*dt;
    
    % Strain weakeing
    ind = strainm > w_1;
    phim(ind)    = phi(Im(ind))-(strainm(ind)-w_1)/(w_2-w_1).*(phi(Im(ind))-phi_w(Im(ind)));
    Cm(ind)      = C(Im(ind))-(strainm(ind)-w_1)/(w_2-w_1).*(C(Im(ind))-C_w(Im(ind)));
    
    ind = strainm > w_2;
    phim(ind)    = phi_w(Im(ind));
    Cm(ind)      = C_w(Im(ind));
    %==========================================================================

    %=============================================
    % Calculating temperature
    subgrid_diffusion_stresses;
    stress_rotation;
    %=============================================
    
    %=============================================
    % Calculating temperature
    if Temperature == 1
        temperature_direct_solver;
        toc, fprintf('for temperature calculation!\n');
    end
    %=============================================


    %=============================================
    % Move markers
    move_marker;
    move_surface;
    move_beam;
    toc, fprintf('for moving makers!\n');
    %=============================================
    
    
    %=============================================
    % Delete markers out of grid
    outgrid_marker;
    %=============================================

    %=============================================
    % New markers from sides
    incoming_marker;
    toc, fprintf('for outgoing/incoming markers!\n');
    %=============================================
    
    %=============================================
    % Surface process
    if  Surface_diffusion == 1 && timestep>1
        surface_calculation;
        toc, fprintf('for surface process!\n');
    end
    %=============================================

    
    if Beam_function == 1
        beam_function;
    end


    time = time + dt;

    %======================================================================
    % Visualization begin
    %======================================================================


    if brutus == 0
        figure(3), clf
        
        for i=1:20
            Phase1  =   find(Im == i);
            marksize = 5;
            hold on
            plot(xm(Phase1),ym(Phase1),'.','Color',Colormaps(i,:),'MarkerSize',marksize)
        end
        
        plot(surface_x,surface_y,'r'), hold on
        
        axis image, axis ij
        title(['Time: ',num2str((time)/SecYear/1e6),' Ma'])
%         plot(x2d_b,y2d_b,'k',x2d_b',y2d_b','k')
%         quiver(x2d_b,y2d_b,Vx2db,Vy2db,'r','LineWidth',1.5)
        E2nd_s_2d   =   reshape(E2nd_s,ny+1,nx+1);
        eta_s_2d    =   reshape(eta_s,ny+1,nx+1);
        T2nd_s_2d   =   reshape(T2nd_s,ny+1,nx+1);
                
        hold off
                
        figure(8)
        plot(surface_x,surface_y,'b'), hold off
        axis ij
        
        figure(4), clf
        colormap jet
        
        subplot(311)
        pcolor(x_Vx(1:end-1),y_Vy(1:end-1),log10(E2nd_s_2d(1:end-1,1:end-1))), caxis([-16 -12])
        shading interp
        colorbar
        axis image, axis ij
        title('E2nd ')
        
        subplot(312)
        pcolor(x_Vx(1:end-1),y_Vy(1:end-1),log10(eta_s_2d(1:end-1,1:end-1))), caxis(log10([eta_min eta_max]))
        shading interp
        colorbar
        axis image, axis ij
        title(['\eta_{s}   ',    num2str(dt/SecYear)])
        
        subplot(313)
        pcolor(x_Vx(1:end-1),y_Vy(1:end-1),(T2nd_s_2d(1:end-1,1:end-1)))
        shading interp
        colorbar
        axis image, axis ij
        title(['T2nd'])
        drawnow
    end

    %==========================================================================
    % Visualization end
    %==========================================================================


    fprintf('dt   = %d years\n', dt/SecYear)
    fprintf('Time = %d years\n\n', time/SecYear)

    toc, fprintf('for complete timestep\n===============\nMarknum: %d\n===============\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n\n', marknum);    

    %======================== SAVE OUTPUT FILE ============================
    if mod(timestep,create_output)==0 || timestep==2
        
        fname = ['Compression_',num2str(1e6+timestep),'.mat'];
        cd OUTPUT
        save([char(fname)]   ,'Vx2d_s','Vy2d_s','E2nd_s','T2nd_s','xm','Txx','Txy',...
            'ym','Im','eta_s','Pm','P2d','strainm','Lx','Ly','rho_s','strain','lambda_s','mym',...
            'nx','ny','time','dt','SecYear','x','y','surface_y','iterations','ind_plast','E2ndm','beam_y','surface_x')
        cd ..
    end

    % Save breakpoint file
    if mod(timestep,create_breakpoint)==0
        fname = ['Breakpoint.mat'];
        save(char(fname))
%         break
    end
end
