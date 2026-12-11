
%%  Pore fluid model for site 1082:  Includes deposition of sediment

clear all;
clc;

load site807.mat
%load r807.mat
load site807full.mat
%%
%for r = 1:13
%clf(figure(r));
%end;
%%
%load site807all.mat
%dep = site807all(:,1);                                  % Depth data from pore-water site (m)
%Mgdata = site807all(:,2);


dep2 = site807(:,1);
Mgisodata = site807(:,2);                              % Mg concentration data (mM)
delta26pw = site807(:,3);                              % delta25 Mg isotope data (per mil)
delta25pw = zeros(length(delta26pw));
xerror = site807(:,4);                              % delta26 Mg isotope data (per mil)

dep3 = site807full(:,1);
Mgdepth = site807full(:,2);
Cadepth = site807full(:,3);
Srdepth = site807full(:,4);
d44Cadata = site807full(:,5);
d26Mgdata_s = site807full(:,7);
dep4 = site807full(:,6);

dep5 = site807full(:,8);
Mgdepth_sDL = site807full(:,9);
Srdepth_sDL = site807full(:,10);
dep6 = site807full(:,11);
Mgdepth_sHS = site807full(:,12);
Srdepth_sHS = site807full(:,13);
time2 = site807full(:,14);
Mgtime = site807full(:,15);

%---------------Define the Time Scale
%
%dz = 10;   %resolution of vertical grid (in meters)

z(1) = 10;

dt = 1000/2; %floor(0.99*(1/D24(1))*((dz^2)/2));                     %Time Step (yr)

tstep = (1703*35/5*3+9000)*2;  %1703*35/5*4+9000;                                         %Number of timesteps in model run.  

tend = dt*tstep;                                                  %Duration of Integration (yr).  Taken from deepest. sed age.

for rr = 1:tend/dt+1;
    time(rr) = rr*dt;
end

k = 1:1000;

psi_init = 0.82;                            %  initial porosity
psi(k) = 0.5*exp(-1*k/500)+0.32;             %  porosity as a function of depth in the sediment column

t = 1:length(time);                          % vector of timesteps
t_tstep = 8*35*3*0.75;                       % every t_tstep, a unit of sediment is added to the top of the sediment column.
p = mod(t,t_tstep);                          % when the timestep is divisible by t_tstep so that the answer is an integer, p = 0 and sediment will be added to column

h(k) = (1-psi(k))/(1-psi(1));                %  uncompacted thickness of each 1 meter sediment layer
z_unc = sum(h(k));                           %  total height of uncompacted sediment column
sedrate_unc = z_unc/(dt*tstep);              %  sedimentation rate of uncompacted sediment (assuming constant sed rate over time (m/yr)
dz_tstep = sedrate_unc*dt*t_tstep;           %  thickness added to sed column per t_tstep time step.  

sed_step = ceil(tstep/t_tstep);              %  number of time steps that dz_tstep meters of uncompacted sediment are added
v_pf_dt = dz_tstep*psi_init;                 %  volume of uncompacted pore fluid added to the column per t_tstep time step (m3)
%
%---------------Isotope Systematics ----------------------------------------

%  Magnesium ---------

Mg2524STD = 0.12663;                    % 25Mg/24Mg ratio for SRM980 STD (not DSM3)
Mg2624STD = 0.13932;                    % 26Mg/24Mg ratio for SRM980 STD (not DSM3)
delta25MgSW = -0.37;
delta26MgSW = -0.77;  
Mg2524SW = (delta25MgSW./1000 + 1).*Mg2524STD;
Mg2624SW = (delta26MgSW./1000 + 1).*Mg2624STD;

%  Calcium -----------

Ca4440STD = 0; %
delta44CaSW = 0.9; 
Ca4440SW = (delta44CaSW./1000 + 1).*Ca4440STD;

%  Strontium ---------

%  Boron -------------
    
%--------------------------------------------------------------------------

%  Change thickness of sediment to account for compaction
%  Calculate flux of pore fluid due to compaction


%---------------  Variables for porosity to unpack sediment column

omega = dz_tstep*(1-psi_init);      %  define variables for porosity as a function of depth
zeta = 0.37;
gamma = 0.33;
beta = -1/750;
z0 = 4;                               %  initial guess to solve for the compacted height as a function of depth

depth = zeros(sed_step+1,tstep+1);    %  define matrix of sed depth vs. time (~200 x 1700)
zed = zeros(size(depth));
psi = zeros(size(zed));
d_psi = zeros(size(zed));
w = zeros(size(zed));
V_sed = zeros(size(zed));             %  Volume of sediment (in m3) as a function of depth

%--------------------------------------------------------------------------

%---------------  Set up equations for each element and isotope -----------



eps26 = zeros(sed_step+1,1);

D24 = zeros(size(zed)); D86 = zeros(size(zed)); D40 = zeros(size(zed));

Temp = zeros(size(zed));
Tp0 = 4;                        %Bottom water temp (C)
Tgrad = 0.22;                   %Geothermal Gradient (C/m)

C1 = zeros(sed_step+1,1); C2 = zeros(sed_step+1,1); C3 = zeros(sed_step+1,1); C4 = zeros(sed_step+1,1);
C5 = zeros(sed_step+1,1); C6 = zeros(sed_step+1,1); C7 = zeros(sed_step+1,1); C8 = zeros(sed_step+1,1);
C9 = zeros(sed_step+1,1); C10 = zeros(sed_step+1,1); C11 = zeros(sed_step+1,1); C12 = zeros(sed_step+1,1);
C13 = zeros(sed_step+1,1); C14 = zeros(sed_step+1,1); C15 = zeros(sed_step+1,1); C16 = zeros(sed_step+1,1);
C17 = zeros(sed_step+1,1); C18 = zeros(sed_step+1,1); C19 = zeros(sed_step+1,1); C20 = zeros(sed_step+1,1);
C21 = zeros(sed_step+1,1); C22 = zeros(sed_step+1,1); C23 = zeros(sed_step+1,1); C24 = zeros(sed_step+1,1);
C25 = zeros(sed_step+1,1); C26 = zeros(sed_step+1,1); C27 = zeros(sed_step+1,1); C28 = zeros(sed_step+1,1);
C29 = zeros(sed_step+1,1); C30 = zeros(sed_step+1,1); 

dD24_dz = zeros(size(zed)); dD86_dz = zeros(size(zed));  dD40_dz = zeros(size(zed));

dpsi_dz = zeros(size(zed)); zed_dm1 = zeros(size(zed)); zed_dp1 = zeros(size(zed));
Mg24 = zeros(sed_step+2,tstep+1); Mg25 = zeros(size(Mg24)); Mg26 = zeros(size(Mg24));
Sr86 = zeros(size(Mg24)); Sr87 = zeros(size(Mg24)); Sr88 = zeros(size(Mg24));
Ca40 = zeros(size(Mg24)); Ca42 = zeros(size(Mg24)); Ca44 = zeros(size(Mg24));
Mg24_s = zeros(sed_step+2,tstep+1); Mg25_s = zeros(size(Mg24)); Mg26_s = zeros(size(Mg24));
Sr86_s = zeros(size(Mg24)); Sr87_s = zeros(size(Mg24)); Sr88_s = zeros(size(Mg24));
Ca40_s = zeros(size(Mg24)); Ca42_s = zeros(size(Mg24)); Ca44_s = zeros(size(Mg24));
Mgtot = zeros(size(Mg24)); Mgtot_s = zeros(size(Mg24)); Catot = zeros(size(Mg24));
Catot_s = zeros(size(Mg24)); Srtot = zeros(size(Mg24)); Srtot_s = zeros(size(Mg24));

R = zeros(size(Mg24)); Rnet = zeros(size(Mg24)); Rnet_Sr = zeros(size(Mg24));
M = zeros(size(Mg24)); d26Mg = zeros(size(Mg24)); d26Mg_s = zeros(size(Mg24));
d26Mg_stot = zeros(size(Mg24)); Mgtotal_s = zeros(size(Mg24)); d44Ca = zeros(size(Mg24));
d44Ca_s = zeros(size(Mg24)); d87Sr = zeros(size(Mg24)); d87Sr_s = zeros(size(Mg24));
MgSW = zeros(size(Mg24)); CaSW = zeros(size(Mg24));

%--------------------------------------------------------------------------

        
        %--------------Magnesium Isotope Stuff

        Mg2524STD = 0.12663;                                  % 25Mg/24Mg ratio for SRM980 STD (not DSM3)
        Mg2624STD = 0.13932;                                  % 26Mg/24Mg ratio for SRM980 STD (not DSM3)

        delta26MgSW = -0.82;
        delta25MgSW = 0.52*delta26MgSW;
        
        delta26Mgsed = -4.5; 
        delta25Mgsed = 0.52*delta26Mgsed;
    
        Mg2524SW = (delta25MgSW./1000 + 1).*Mg2524STD;
        Mg2624SW = (delta26MgSW./1000 + 1).*Mg2624STD;
        
        Mg2524sed = (delta25Mgsed./1000 + 1).*Mg2524STD;
        Mg2624sed = (delta26Mgsed./1000 + 1).*Mg2624STD;
        
        %-------------Strontium Isotope Stuff
        
        Sr8786STD = 7/9.86; %
        Sr8886STD = 82.58/9.86; %
        
        delta88SrSW = 0; 
        delta88Srsed = -0.1; 
        
        Sr8786SW = 7/9.86; %
        Sr8886SW = 82.58/9.86;
        
        Sr8786sed = 7/9.86; %
        Sr8886sed = 82.58/9.86;
        
        %-------------Calcium Isotope Stuff
         
        Ca4440STD = 2.086/96.941; %
        Ca4240STD = 0.647/96.941; %
        
        delta42CaSW = 0.45; %
        delta44CaSW = 0.9; %
        
        delta42Cased = -0.3; %
        delta44Cased = -0.6; %
        
        Ca4440SW = (delta44CaSW./1000+1).*Ca4440STD; %
        Ca4240SW = (delta42CaSW./1000+1).*Ca4240STD; %
        
        Ca4440sed = (delta44Cased./1000+1).*Ca4440STD; %
        Ca4240sed = (delta42Cased./1000+1).*Ca4240STD; %
        
        % ------------ Recrystallization Rate Stuff -------------------
        
      
        K_MgCa = 0.0024;
        K_MgCa_b = 0.0017;
        K_SrCa = 0.016;
        K_Ca = 1;
        
        Xtal_1 = 0.09e-6;
        Xtal_2 = 140;
        Xtal_3 = 0.001e-6;
        
        Mg_solid = 22e-3;
        Ca_solid = 9.65;
        Sr_solid = 1.65e-3;
        
        alpha_26Mg = 0.9963;
        alpha_25Mg = 0.998;
        
        %------------------- NUMERICAL STUFF --------------------------

for r = 1;                                                                  %  Set variables for initial sediment layer
   
    w(end,r) = 0;
    COMP1 = @(z)((z*(1-(gamma*exp(beta*(0+0.5*z))+zeta))-omega));
    z_new(r) = fzero(COMP1,z0);
    zed(end,r) = z_new(r);
    depth(end,r) = z_new(r);
    psi(end,r) = (1-omega/z_new(r));
    d_psi(end,r) = 0;
    V_sed(end,r) = zed(end,r)*(1-psi(end,r));
    
    Temp(end,:) = Tp0;
    
    D24(end,r) = ((3.43 + 0.144*Temp(end,r))*1e-6)*(60*60*24*365.15./(100.^2))/(1-log(psi(end,r).^2));
    D86(end,r) = ((3.69 + 0.169*Temp(end,r))*1e-6)*(60*60*24*365.15./(100.^2))/(1-log(psi(end,r).^2));
    D40(end,r) = ((3.60 + 0.179*Temp(end,r))*1e-6)*(60*60*24*365.15./(100.^2))/(1-log(psi(end,r).^2));
    
    Mg24_s(end,r) = 2*Mg_solid;
    Mg25_s(end,r) = Mg24_s(end,r)*Mg2524sed;
    Mg26_s(end,r) = Mg24_s(end,r)*Mg2624sed;
    
    Ca40_s(end,r) = Ca_solid;
    Ca42_s(end,r) = Ca40_s(end,r)*Ca4240sed;
    Ca44_s(end,r) = Ca40_s(end,r)*Ca4440sed;
    
    Sr86_s(end,r) = Sr_solid;
    Sr87_s(end,r) = Sr86_s(end,r)*Sr8786sed;
    Sr88_s(end,r) = Sr86_s(end,r)*Sr8886sed;
    
    
    R(end,r) = Xtal_3 + Xtal_1*exp(-depth(end,r)/Xtal_2);
    
    M(end,r) = 2.8*(1-psi(end,r))/psi(end,r);
    
end


%
 
for r = 2:2*t_tstep       % the first time-step of sediment addition (r = 2:8)
    
    if p(r) == 0;
        
        for n = 1:r/t_tstep;
        
        zed(end-r/t_tstep+n-1,r) = zed(end-r/t_tstep+n,r-1);
        psi(end-r/t_tstep+n-1,r) = psi(end-r/t_tstep+n,r-1);
        d_psi(end-r/t_tstep+n-1,r) = d_psi(end-r/t_tstep+n,r-1);
        Temp(end-r/t_tstep+n-1,r) = Temp(end-r/t_tstep+n,r-1);
        depth(end-r/t_tstep+n-1,r) = depth(end-r/t_tstep+n,r-1);
        V_sed(end-r/t_tstep+n-1,r) = V_sed(end-r/t_tstep+n,r-1);
        Mg24(end-r/t_tstep+n-1,r) = Mg24(end-r/t_tstep+n,r-1);
        Mg25(end-r/t_tstep+n-1,r) = Mg25(end-r/t_tstep+n,r-1);
        Mg26(end-r/t_tstep+n-1,r) = Mg26(end-r/t_tstep+n,r-1);
        Ca40(end-r/t_tstep+n-1,r) = Ca40(end-r/t_tstep+n,r-1);
        Ca42(end-r/t_tstep+n-1,r) = Ca42(end-r/t_tstep+n,r-1);
        Ca44(end-r/t_tstep+n-1,r) = Ca44(end-r/t_tstep+n,r-1);
        Sr86(end-r/t_tstep+n-1,r) = Sr86(end-r/t_tstep+n,r-1);
        Sr87(end-r/t_tstep+n-1,r) = Sr87(end-r/t_tstep+n,r-1);
        Sr88(end-r/t_tstep+n-1,r) = Sr88(end-r/t_tstep+n,r-1);
        
        w(end-r/t_tstep+n-1,r) = w(end-r/t_tstep+n,r-1) + (zed(end-r/t_tstep+n-1,r)/dt)*(1/(-1.*psi(end-r/t_tstep+n-1,r))).*(d_psi(end-r/t_tstep+n,r)+d_psi(end-r/t_tstep+n-1,r));
        
        % Diffusion Coefficient for Mg in m2/yr
        
        D24(end-r/t_tstep+n-1,r) = D24(end-r/t_tstep+n,r-1);
        D86(end-r/t_tstep+n-1,r) = D86(end-r/t_tstep+n,r-1);
        D40(end-r/t_tstep+n-1,r) = D40(end-r/t_tstep+n,r-1);
        
        Mg24_s(end-r/t_tstep+n-1,r) = Mg24_s(end-r/t_tstep+n,r-1);
        Mg25_s(end-r/t_tstep+n-1,r) = Mg25_s(end-r/t_tstep+n,r-1);
        Mg26_s(end-r/t_tstep+n-1,r) = Mg26_s(end-r/t_tstep+n,r-1);
        Ca40_s(end-r/t_tstep+n-1,r) = Ca40_s(end-r/t_tstep+n,r-1);
        Ca42_s(end-r/t_tstep+n-1,r) = Ca42_s(end-r/t_tstep+n,r-1);
        Ca44_s(end-r/t_tstep+n-1,r) = Ca44_s(end-r/t_tstep+n,r-1);
        Sr86_s(end-r/t_tstep+n-1,r) = Sr86_s(end-r/t_tstep+n,r-1);
        Sr87_s(end-r/t_tstep+n-1,r) = Sr87_s(end-r/t_tstep+n,r-1);
        Sr88_s(end-r/t_tstep+n-1,r) = Sr88_s(end-r/t_tstep+n,r-1);
        end
         
        COMP = @(z)(z*(1-(gamma*exp(beta*(depth(end,r-1)+0.5*z))+zeta))-omega);
        z_new(r/t_tstep) = fzero(COMP,z0);
            
        depth(end,r) = depth(end,r-1) + z_new(r/t_tstep);
        zed(end,r) = z_new(r/t_tstep);
        psi(end,r) = (1-omega/z_new(r/t_tstep));
        Temp(end,r) = Temp(end,r-1) + Tgrad;  
        d_psi(:,r) = psi(:,r-1)-psi(:,r);
        V_sed(end,r) = zed(end,r).*(1-psi(end,r));
        
        R(end,r) = Xtal_3 + Xtal_1*exp(-depth(end,r)/Xtal_2);
        
       M(end,r) = 2.7*(1-psi(end,r))/psi(end,r);
       
        for k = 1:sed_step+1
            if d_psi(k,r) < 0;
            d_psi(k,r) =0;
            else
            end
        end
        
        w(end,r) = (zed(end-r/t_tstep+n-1,r)/dt)*(1/(-1*psi(end,r)).*(d_psi(end-r/t_tstep,r)+d_psi(end-r/t_tstep-1,r)));
        w(end-r/t_tstep,r) = w(end,r);
          
        % Specify variables at end box 
        D24(end,r) = ((3.43 + 0.144*Temp(end,r))*1e-6)*(60*60*24*365.15./(100.^2))/(1-log(psi(end,r).^2));
        D86(end,r) = ((3.69 + 0.169*Temp(end,r))*1e-6)*(60*60*24*365.15./(100.^2))/(1-log(psi(end,r).^2));
        D40(end,r) = ((3.60 + 0.179*Temp(end,r))*1e-6)*(60*60*24*365.15./(100.^2))/(1-log(psi(end,r).^2));
        
        Mg24_s(end,r) = Mg24_s(end,1);
        Mg25_s(end,r) = Mg25_s(end,1);
        Mg26_s(end,r) = Mg26_s(end,1);
        Mg24(end,r) = Mg24(end,r-1);
        Mg25(end,r) = Mg25(end,r-1);
        Mg26(end,r) = Mg26(end,r-1);
        
        Ca40_s(end,r) = Ca40_s(end,1);
        Ca40(end,r) = Ca40(end,r-1);
        
        Sr86_s(end,r) = Sr86_s(end,1);
        Sr87_s(end,r) = Sr87_s(end,1);
        Sr88_s(end,r) = Sr88_s(end,1);
        Sr86(end,r) = Sr86(end,r-1);
        Sr87(end,r) = Sr87(end,r-1);
        Sr88(end,r) = Sr88(end,r-1);
        
        
    else
        
        depth(:,r) = depth(:,r-1);
        zed(:,r) = zed(:,r-1);
        psi(:,r) = psi(:,r-1);
        w(:,r) = w(:,r-1);
        Temp(:,r) = Temp(:,r-1);
        d_psi(:,r) = 0;
        V_sed(:,r) = V_sed(:,r-1);
        
        R(:,r) = R(:,r-1); %1e-6*exp(-depth(:,r-1)/50);
        M(:,r) = M(:,r-1);
        
        Mg24(:,r) = Mg24(:,r-1);
        Mg25(:,r) = Mg26(:,r-1);
        Mg26(:,r) = Mg26(:,r-1);
        Ca40(:,r) = Ca40(:,r-1);
        Ca42(:,r) = Ca42(:,r-1);
        Ca44(:,r) = Ca44(:,r-1);
        Sr86(:,r) = Sr86(:,r-1);
        Sr87(:,r) = Sr87(:,r-1);
        Sr88(:,r) = Sr88(:,r-1);
        
        D24(:,r) = D24(:,r-1);
        D86(:,r) = D86(:,r-1);
        D40(:,r) = D40(:,r-1);
        
        Mg24_s(:,r) = Mg24_s(:,r-1);
        Mg25_s(:,r) = Mg25_s(:,r-1);
        Mg26_s(:,r) = Mg26_s(:,r-1);
        Ca40_s(:,r) = Ca40_s(:,r-1);
        Ca42_s(:,r) = Ca42_s(:,r-1);
        Ca44_s(:,r) = Ca44_s(:,r-1);
        Sr86_s(:,r) = Sr86_s(:,r-1);
        Sr87_s(:,r) = Sr87_s(:,r-1);
        Sr88_s(:,r) = Sr88_s(:,r-1);
     
        w(end,r) = 0;
        
        
    end
end

for r = 2*t_tstep:length(time);                                                     %  March sediment layer deposition forward in time.
    
    if p(r) == 0;                                                           % if p(r) = 0, sediment is deposited
        
        for n = 1:r/t_tstep;
        
        zed(end-r/t_tstep+n-1,r) = zed(end-r/t_tstep+n,r-1);
        psi(end-r/t_tstep+n-1,r) = psi(end-r/t_tstep+n,r-1);
        d_psi(end-r/t_tstep+n-1,r) = d_psi(end-r/t_tstep+n,r-t_tstep);
        Temp(end-r/t_tstep+n-1,r) = Temp(end-r/t_tstep+n,r-1);
        depth(end-r/t_tstep+n-1,r) = depth(end-r/t_tstep+n,r-1);
        V_sed(end-r/t_tstep+n-1,r) = V_sed(end-r/t_tstep+n,r-1);
        
        R(end-r/t_tstep+n-1,r) = Xtal_3 + Xtal_1*exp(-depth(end-r/t_tstep+n-1,r)/Xtal_2);
        
        M(end-r/t_tstep+n-1,r) = 2.7*(1-psi(end-r/t_tstep+n-1,r))/psi(end-r/t_tstep+n-1,r);
        
        D24(end-r/t_tstep+n-1,r) = D24(end-r/t_tstep+n,r-1);
        D86(end-r/t_tstep+n-1,r) = D86(end-r/t_tstep+n,r-1);
        D40(end-r/t_tstep+n-1,r) = D40(end-r/t_tstep+n,r-1);
        
        end
         
        COMP = @(z)(z*(1-(gamma*exp(beta*(depth(end,r-1)+0.5*z))+zeta))-omega);
        z_new(r/t_tstep) = fzero(COMP,z0);
            
        depth(end,r) = depth(end,r-1) + z_new(r/t_tstep);
        zed(end,r) = z_new(r/t_tstep);
        psi(end,r) = (1-omega/z_new(r/t_tstep));
        Temp(end,r) = Temp(end,r-1) + Tgrad;  
        d_psi(:,r) = psi(:,r-1)-psi(:,r);
        V_sed(:,r) = zed(:,r).*(1-psi(:,r));
        
        R(end,r) = Xtal_3 + Xtal_1*exp(-depth(end,r)/Xtal_2);
        
        M(end,r) = 2.7*(1-0.2)/0.2; %2.7*(1-psi(end,r))/psi(end,r);
       
        
        for k = 1:sed_step+1
            if d_psi(k,r) < 0;
            d_psi(k,r) =0;
            else
            end
        end
        w(end,r) = (1/(-1*0.2))*(0.25)*zed(end,r) - .0000; %(d_psi(end-r/t_tstep+n,r)+d_psi(end-r/t_tstep+n-1,r));
        for n = 1:r/t_tstep;
        w(end-n,r) = (w(end-n+1,r-t_tstep) + (1/(-1.*psi(end-n,r))).*(d_psi(end-n,r)).*zed(end-n,r))- .0000; %+d_psi(end-n+1,r));
        end
        w(end-r/t_tstep+1,r) = (w(end-r/t_tstep+2,r)) - .0000;
        
        D24(end,r) = ((3.43 + 0.144*Temp(end,r))*1e-6)*(60*60*24*365.15./(100.^2))/(1-log(psi(end,r).^2)); %(1-log(psi(end,r).^2));
        D86(end,r) = ((3.69 + 0.169*Temp(end,r))*1e-6)*(60*60*24*365.15./(100.^2))/(1-log(psi(end,r).^2)); %(1-log(psi(end,r).^2));
        D40(end,r) = ((3.60 + 0.179*Temp(end,r))*1e-6)*(60*60*24*365.15./(100.^2))/(1-log(psi(end,r).^2)); %(1-log(psi(end,r).^2));
       
    else                                                                         %  if p(r) does not = 0, then no sediment is deposited
        depth(:,r) = depth(:,r-1);
        zed(:,r) = zed(:,r-1);
        psi(:,r) = psi(:,r-1);
        w(:,r) = -0.0000;
        Temp(:,r) = Temp(:,r-1);
        d_psi(:,r) = 0; 
        V_sed(:,r) = V_sed(:,r-1);
        R(:,r) = R(:,r-1);
        M(:,r) = M(:,r-1);
        
        D24(:,r) = D24(:,r-1);
        D86(:,r) = D86(:,r-1);
        D40(:,r) = D40(:,r-1);
        
    end
    
end

for r = 2*t_tstep:length(time); 
        %--------------------  CHEMISTRY ---------------------------------
        
        %  this step is done for numerical reasons to make our uneven grid
        %  stable and to define all the gradients in porosity, diffision
        %  coefficients, etc.
        
    for k = 1:((r-p(r))/t_tstep-1);  
        zed_dm1(end-k,r) = 0.5*(zed(end-k-1,r)+zed(end-k,r));
        zed_dp1(end-k,r) = 0.5*(zed(end-k+1,r)+zed(end-k,r));
        
        dD24_dz(end-k,r) = (D24(end-k+1,r)-D24(end-k,r))/zed_dp1(end-k,r);
        dD86_dz(end-k,r) = (D86(end-k+1,r)-D86(end-k,r))/zed_dp1(end-k,r);
        dD40_dz(end-k,r) = (D40(end-k+1,r)-D40(end-k,r))/zed_dp1(end-k,r);
        
        dpsi_dz(end-k,r) = (psi(end-k+1,r)-psi(end-k,r))/zed_dp1(end-k,r);
        
    end   
    
    for k = (r-p(r))/t_tstep;        
        zed_dp1(end-k,r) = 0.5*(zed(end-k+1,r)+zed(end-k,r));
        zed_dm1(end,r) = 0.5*(zed(end-1,r)+zed(end,r));
        
        dD24_dz(end-k,r) = (D24(end-k+1,r)-D24(end-k,r))/zed_dp1(end-k,r);
        dD86_dz(end-k,r) = (D86(end-k+1,r)-D86(end-k,r))/zed_dp1(end-k,r);
        dD40_dz(end-k,r) = (D40(end-k+1,r)-D40(end-k,r))/zed_dp1(end-k,r);
        
        dpsi_dz(end-k,r) = (psi(end-k+1,r)-psi(end-k,r))/zed_dp1(end-k,r);
    end   
end

%
        %  
    
for r = 2*t_tstep:length(time)-1;  
    
    for k = 1:((r-p(r))/t_tstep-1);
        tmpdD241 = -zed_dp1(end-k,r)*D24(end-k-1,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        tmpdD242 = (zed_dp1(end-k,r)-zed_dm1(end-k+1,r))*D24(end-k,r)/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        tmpdD243 = zed_dm1(end-k+1,r)*D24(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        dD24_dz(end-k,r) = tmpdD241 + tmpdD242 + tmpdD243;
        
        tmpdD861 = -zed_dp1(end-k,r)*D86(end-k-1,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        tmpdD862 = (zed_dp1(end-k,r)-zed_dm1(end-k+1,r))*D86(end-k,r)/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        tmpdD863 = zed_dm1(end-k+1,r)*D86(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        dD86_dz(end-k,r) = tmpdD861 + tmpdD862 + tmpdD863;
        
        tmpdD401 = -zed_dp1(end-k,r)*D40(end-k-1,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        tmpdD402 = (zed_dp1(end-k,r)-zed_dm1(end-k+1,r))*D40(end-k,r)/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        tmpdD403 = zed_dm1(end-k+1,r)*D40(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        dD40_dz(end-k,r) = tmpdD401 + tmpdD402 + tmpdD403;
        
        tmpdp1 = -zed_dp1(end-k,r)*psi(end-k-1,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        tmpdp2 = (zed_dp1(end-k,r)-zed_dm1(end-k+1,r))*psi(end-k,r)/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        tmpdp3 = zed_dm1(end-k+1,r)*psi(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        dpsi_dz(end-k,r) = tmpdp1 + tmpdp2 + tmpdp3;
    end 
%
    for k = 1:(r-p(r))/t_tstep;
        
        C1(end-k) = 2*D24(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C2(end-k) = 2*D24(end-k,r)/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C3(end-k) = 2*D24(end-k,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        C4(end-k) = w(end-k,r)*-1*zed_dp1(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C5(end-k) = w(end-k,r)*(zed_dp1(end-k,r)-zed_dm1(end-k+1,r))/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C6(end-k) = w(end-k,r)*zed_dm1(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        C7(end-k) = dD24_dz(end-k,r)*-1*zed_dp1(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C8(end-k) = dD24_dz(end-k,r)*(zed_dp1(end-k,r)-zed_dm1(end-k+1,r))/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C9(end-k) = dD24_dz(end-k,r)*zed_dm1(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        C10(end-k) = (D24(end-k,r)/psi(end-k,r))*dpsi_dz(end-k,r)*-1*zed_dp1(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C11(end-k) = (D24(end-k,r)/psi(end-k,r))*dpsi_dz(end-k,r)*(zed_dp1(end-k,r)-zed_dm1(end-k+1,r))/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C12(end-k) = (D24(end-k,r)/psi(end-k,r))*dpsi_dz(end-k,r)*zed_dm1(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        %  Sr -------------------------------------------------------------
        
        C13(end-k) = 2*D86(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C14(end-k) = 2*D86(end-k,r)/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C15(end-k) = 2*D86(end-k,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        C16(end-k) = (D86(end-k,r)/psi(end-k,r))*dpsi_dz(end-k,r)*-1*zed_dp1(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C17(end-k) = (D86(end-k,r)/psi(end-k,r))*dpsi_dz(end-k,r)*(zed_dp1(end-k,r)-zed_dm1(end-k+1,r))/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C18(end-k) = (D86(end-k,r)/psi(end-k,r))*dpsi_dz(end-k,r)*zed_dm1(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        C25(end-k) = dD86_dz(end-k,r)*-1*zed_dp1(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C26(end-k) = dD86_dz(end-k,r)*(zed_dp1(end-k,r)-zed_dm1(end-k+1,r))/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C27(end-k) = dD86_dz(end-k,r)*zed_dm1(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));    
                
        %  Ca -------------------------------------------------------------
        
        C19(end-k) = 2*D40(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C20(end-k) = 2*D40(end-k,r)/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C21(end-k) = 2*D40(end-k,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        C22(end-k) = (D40(end-k,r)/psi(end-k,r))*dpsi_dz(end-k,r)*-1*zed_dp1(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C23(end-k) = (D40(end-k,r)/psi(end-k,r))*dpsi_dz(end-k,r)*(zed_dp1(end-k,r)-zed_dm1(end-k+1,r))/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C24(end-k) = (D40(end-k,r)/psi(end-k,r))*dpsi_dz(end-k,r)*zed_dm1(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        
        C28(end-k) = dD40_dz(end-k,r)*-1*zed_dp1(end-k,r)/(zed_dm1(end-k+1,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));
        C29(end-k) = dD40_dz(end-k,r)*(zed_dp1(end-k,r)-zed_dm1(end-k+1,r))/(zed_dm1(end-k+1,r)*zed_dp1(end-k,r));
        C30(end-k) = dD40_dz(end-k,r)*zed_dm1(end-k+1,r)/(zed_dp1(end-k,r)*(zed_dm1(end-k+1,r)+zed_dp1(end-k,r)));    
    end
end

for r = 2*t_tstep:length(time)-1; 
    
%%
%clc;
        
     % --------------------------------------------------------------------
     % --------------------------------------------------------------------
     % MAGNESIUM ----------------------------------------------------------
        if r < 15*t_tstep
            Mg24(end-(r-p(r))/t_tstep,r) = 41.5e-3; %29.2e-3;
        elseif r < 96*t_tstep
            Mg24(end-(r-p(r))/t_tstep,r) = 41.5e-3; %29.2e-3; % + ((r-15*t_tstep)/(length(time))*4.9/1000);    
        else
            Mg24(end-(r-p(r))/t_tstep,r) = 41.5e-3; %12.1e-3 + ((0.95*r-25*t_tstep)/(length(time))*38.36/1000);  
        end  %  concentration of Mg in the pore fluid at upper boundary in mol/m3 (1000 x mol/L)
    Mg25(end-(r-p(r))/t_tstep,r) = Mg24(end-(r-p(r))/t_tstep,r)*Mg2524SW;
    Mg26(end-(r-p(r))/t_tstep,r) = Mg24(end-(r-p(r))/t_tstep,r)*Mg2624SW;
    
    Mgtot(end-(r-p(r))/t_tstep,r) = Mg24(end-(r-p(r))/t_tstep,r)+Mg25(end-(r-p(r))/t_tstep,r)+Mg26(end-(r-p(r))/t_tstep,r);
    
    MgSW(1,r) = Mgtot(end-(r-p(r))/t_tstep,r);
    
    Mg24_s(end-(r-p(r))/t_tstep,r) = Mg_solid; %15e-3 + (r/length(time))*7.5/1000; %Mg_solid;                    %  concentration of Mg in the solid at the upper boundary in mol/m3
    Mg25_s(end-(r-p(r))/t_tstep,r) = Mg24_s(end-(r-p(r))/t_tstep,r)*Mg2524sed;
    Mg26_s(end-(r-p(r))/t_tstep,r) = Mg24_s(end-(r-p(r))/t_tstep,r)*Mg2624sed;
    
    Mg24_s(end,r) = Mg24_s(end,r-1); %15e-3 + (r/length(time))*7.5/1000; %Mg_solid;                    %  concentration of Mg in the solid at the upper boundary in mol/m3
    Mg25_s(end,r) = Mg25_s(end,r-1);
    Mg26_s(end,r) = Mg26_s(end,r-1);
     
    Mgtot_s(end-(r-p(r))/t_tstep,r) = Mg24_s(end-(r-p(r))/t_tstep,r)+Mg25_s(end-(r-p(r))/t_tstep,r)+Mg26_s(end-(r-p(r))/t_tstep,r);
    
    %  Lower boundary condition - here finite flux
    
     for k = 1:2
        Mg24_s(end-k+1,2*t_tstep) = Mg_solid;
        Mg25_s(end-k+1,2*t_tstep) = Mg24_s(end-k+1,2*t_tstep)*Mg2524sed;
        Mg26_s(end-k+1,2*t_tstep) = Mg24_s(end-k+1,2*t_tstep)*Mg2624sed;
        Mgtot_s(end-k+1,2*t_tstep) = Mg24_s(end-k+1,2*t_tstep) + Mg25_s(end-k+1,2*t_tstep) + Mg26_s(end-k+1,2*t_tstep);
        
        Mgt_solid = Mg_solid*(1+Mg2524sed+Mg2624sed);
        
        Mg24(end-k+1,2*t_tstep) = 25e-3;
        Mg25(end-k+1,2*t_tstep) = Mg24(end-k+1,2*t_tstep)*Mg2524SW;
        Mg26(end-k+1,2*t_tstep) = Mg24(end-k+1,2*t_tstep)*Mg2624SW;
        Mgtot(end-k+1,2*t_tstep) = Mg24(end-k+1,2*t_tstep) + Mg25(end-k+1,2*t_tstep) + Mg26(end-k+1,2*t_tstep);
        
        Sr86_s(end-k+1,2*t_tstep) = Sr_solid;
        Sr87_s(end-k+1,2*t_tstep) = Sr86_s(end-k+1,2*t_tstep)*Sr8786sed;
        Sr88_s(end-k+1,2*t_tstep) = Sr86_s(end-k+1,2*t_tstep)*Sr8886sed;
        
        Srt_solid = Sr_solid*(1+Sr8786sed+Sr8886sed);
        
        Sr86(end-k+1,2*t_tstep) = 9e-6;
        Sr87(end-k+1,2*t_tstep) = Sr86(end-k+1,2*t_tstep)*Sr8786SW;
        Sr88(end-k+1,2*t_tstep) = Sr86(end-k+1,2*t_tstep)*Sr8886SW;
        
        Ca40_s(end-k+1,2*t_tstep) = Ca_solid;
        Ca42_s(end-k+1,2*t_tstep) = Ca40_s(end-k+1,2*t_tstep)*Ca4240sed;
        Ca44_s(end-k+1,2*t_tstep) = Ca40_s(end-k+1,2*t_tstep)*Ca4440sed;
        Catot_s(end-k+1,2*t_tstep) = Ca40_s(end-k+1,2*t_tstep) + Ca42_s(end-k+1,2*t_tstep) + Ca44_s(end-k+1,2*t_tstep);
        
        Cat_solid = Ca_solid*(1+Ca4240sed+Ca4440sed); %
        
        Ca40(end-k+1,2*t_tstep) = 25e-3;
        Ca42(end-k+1,2*t_tstep) = Ca40(end-k+1,2*t_tstep)*Ca4240SW;
        Ca44(end-k+1,2*t_tstep) = Ca40(end-k+1,2*t_tstep)*Ca4440SW;
        Catot(end-k+1,2*t_tstep) = Ca40(end-k+1,2*t_tstep) + Ca42(end-k+1,2*t_tstep) + Ca44(end-k+1,2*t_tstep);
        
        
     end
    
    %Mg24_s(end,r+1) = Mg24_s(end,r);
    %Mg25_s(end,r+1) = Mg25_s(end,r);
    %Mg26_s(end,r+1) = Mg26_s(end,r);
    
    Rb = 0; 
    a25b = alpha_25Mg;
    a26b = alpha_26Mg;
    a25c = 0.9975;
    a26c = 0.995;
    
    
    
    
    % Mg26(end-r)*(1-2*D24(end,r)*dt/(zed_dm1(end,r)^2)) + Mg26(end-1,r)*(2*D24(end,r)*dt/(zed_dm1(end,r)^2))
    
    %Mg24(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg24(end-1,r)-Mg24(end,r))+Mg24(end,r) - Rb*dt*(2*D24(end,r)/zed_dm1(end,r) + dD_dz(end-1,r) + D24(end,r)*dpsi_dz(end-1,r)/psi(end,r) - w(end,r));
    %Mg25(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg25(end-1,r)-Mg25(end,r))+Mg25(end,r) - a25b*Mg2524SW*Rb*dt*(2*D24(end,r)/zed_dm1(end,r) + dD_dz(end-1,r) + D24(end,r)*dpsi_dz(end-1,r)/psi(end,r) - w(end,r));
    %Mg26(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg26(end-1,r)-Mg26(end,r))+Mg26(end,r) - a26b*Mg2624SW*Rb*dt*(2*D24(end,r)/zed_dm1(end,r) + dD_dz(end-1,r) + D24(end,r)*dpsi_dz(end-1,r)/psi(end,r) - w(end,r));
    
%     Mg24(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg24(end-1,r)-Mg24(end,r))+Mg24(end,r) - Rb*dt; %*(2*D24(end,r)/zed_dm1(end,r) - w(end,r));
%     Mg25(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg25(end-1,r)-Mg25(end,r))+Mg25(end,r) - a25b*Mg2524SW*Rb*dt; %*(2*D24(end,r)/zed_dm1(end,r) - w(end,r));
%     Mg26(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg26(end-1,r)-Mg26(end,r))+Mg26(end,r) - a26b*Mg2624SW*Rb*dt; %*(2*D24(end,r)/zed_dm1(end,r) - w(end,r));
%     
    
    
    
    %Mgtot_s(end,r+1) = Mg24_s(end,r+1)+Mg25_s(end,r+1)+Mg26_s(end,r+1);
    
    % zero flux
       
      if r < 70*t_tstep
            R(end,r+1) = 0;  
        else
            R(end,r+1) = 0; %1.25e-6; %0.45e-6; %1.75e-6; %0.45e-6; %0.95e-6; %1.75e-6;
      end 
    
    
    Mg24(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg24(end-1,r)-Mg24(end,r))+Mg24(end,r) - M(end,r+1)*R(end,r+1)*((K_MgCa_b*(Catot_s(end-1,r)/Catot(end,r)))*Mg24(end,r) - Mg24_s(end-1,r))*dt;
    Mg25(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg25(end-1,r)-Mg25(end,r))+Mg25(end,r) - M(end,r+1)*R(end,r+1)*((K_MgCa_b*a25c*(Catot_s(end-1,r)/Catot(end,r)))*Mg25(end,r) - Mg25_s(end-1,r))*dt;
    Mg26(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg26(end-1,r)-Mg26(end,r))+Mg26(end,r) - M(end,r+1)*R(end,r+1)*((K_MgCa_b*a26c*(Catot_s(end-1,r)/Catot(end,r)))*Mg26(end,r) - Mg26_s(end-1,r))*dt;
     
    Mgtot(end,r+1) = Mg24(end,r+1) + Mg25(end,r+1) + Mg26(end,r+1);
    
% --------------------------MAGNESIUM IN MODEL INTERIOR--------------------
% ------------------- top of sed column when new sed added ----------------

    for k = (r-p(r))/t_tstep-1; 
        
        
        
        tmp1 = dt.*Mg24(end-k-1,r).*(C1(end-k-1)-C4(end-k-1)+C7(end-k-1)+C10(end-k-1));
        tmp2 = dt.*Mg24(end-k-1,r).*(C8(end-k-1)+C11(end-k-1)-C2(end-k-1)-C5(end-k-1)+1./dt);
        tmp3 = dt.*Mg24(end-k,r).*(C3(end-k-1)+C9(end-k-1)+C12(end-k-1)-C6(end-k-1));
    
        Mg24_s(end-k-1,r+1) = Mg24_s(end-k-1,r) + R(end-k-1,r+1)*((K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg24(end-k-1,r) - Mg24_s(end-k-1,r))*dt;
        Mg24(end-k-1,r+1) = tmp1 + tmp2 + tmp3 - M(end-k-1,r+1)*R(end-k-1,r+1)*((K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg24(end-k-1,r) - Mg24_s(end-k-1,r))*dt;
    end 
    for k = (r-p(r))/t_tstep-1; 
        tmp1 = dt.*Mg25(end-k-1,r).*(C1(end-k-1)-C4(end-k-1)+C7(end-k-1)+C10(end-k-1));
        tmp2 = dt.*Mg25(end-k-1,r).*(C8(end-k-1)+C11(end-k-1)-C2(end-k-1)-C5(end-k-1)+1./dt);
        tmp3 = dt.*Mg25(end-k,r).*(C3(end-k-1)+C9(end-k-1)+C12(end-k-1)-C6(end-k-1));
        
        Mg25_s(end-k-1,r+1) = Mg25_s(end-k-1,r) + R(end-k-1,r+1)*((a25b*K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg25(end-k-1,r) - Mg25_s(end-k-1,r))*dt;
        Mg25(end-k-1,r+1) = tmp1 + tmp2 + tmp3 - M(end-k-1,r+1)*R(end-k-1,r+1)*((K_MgCa*a25b*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg25(end-k-1,r) - Mg25_s(end-k-1,r))*dt;
    end
    for k = (r-p(r))/t_tstep-1;       
        tmp1 = dt.*Mg26(end-k-1,r).*(C1(end-k-1)-C4(end-k-1)+C7(end-k-1)+C10(end-k-1));
        tmp2 = dt.*Mg26(end-k-1,r).*(C8(end-k-1)+C11(end-k-1)-C2(end-k-1)-C5(end-k-1)+1./dt);
        tmp3 = dt.*Mg26(end-k,r).*(C3(end-k-1)+C9(end-k-1)+C12(end-k-1)-C6(end-k-1));       
        
        Mg26_s(end-k-1,r+1) = Mg26_s(end-k-1,r) + R(end-k-1,r+1)*((a26b*K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg26(end-k-1,r) - Mg26_s(end-k-1,r))*dt;  
        Mg26(end-k-1,r+1) = tmp1 + tmp2 + tmp3 - M(end-k-1,r+1)*R(end-k-1,r+1)*((K_MgCa*a26b*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg26(end-k-1,r) - Mg26_s(end-k-1,r))*dt;      
    end  
    for k = (r-p(r))/t_tstep-1;
        Mgtot(end-k-1,r+1) = Mg24(end-k-1,r+1)+Mg25(end-k-1,r+1)+Mg26(end-k-1,r+1);
        Mgtot_s(end-k-1,r+1) = (Mg24_s(end-k-1,r+1)+Mg25_s(end-k-1,r+1)+Mg26_s(end-k-1,r+1));
        %Mgtot_s(end,r+1) = Mgtot_s(end-1,r); %*((K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg24(end-k-1,r) - Mg24_s(end-k-1,r))*dt;
    end  
%  Equations for intermediate boxes
                                               %  March sediment layer deposition forward in time.
    
 %   if p(r) == 0;                                                           % if p(r) = 0, sediment is deposited

    for k = 1:(r-p(r))/t_tstep-1;
    tmp4 = dt.*Mg24(end-k-1,r).*(C1(end-k)-C4(end-k)+C7(end-k)+C10(end-k));
    tmp5 = dt.*Mg24(end-k,r).*(C8(end-k)+C11(end-k)-C2(end-k)-C5(end-k)+1./dt);
    tmp6 = dt.*Mg24(end-k+1,r).*(C3(end-k)+C9(end-k)+C12(end-k)-C6(end-k));
        
        Mg24_s(end-k,r+1) = Mg24_s(end-k,r) + R(end-k,r+1)*((K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg24(end-k,r) - Mg24_s(end-k,r))*dt;
        Mg24(end-k,r+1) = tmp4 + tmp5 + tmp6 - M(end-k-1,r+1)*R(end-k,r+1)*((K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg24(end-k,r) - Mg24_s(end-k,r))*dt; 
    end
     for k = 1:(r-p(r))/t_tstep-1;
        tmp4 = dt.*Mg25(end-k-1,r).*(C1(end-k)-C4(end-k)+C7(end-k)+C10(end-k));
        tmp5 = dt.*Mg25(end-k,r).*(C8(end-k)+C11(end-k)-C2(end-k)-C5(end-k)+1./dt);
        tmp6 = dt.*Mg25(end-k+1,r).*(C3(end-k)+C9(end-k)+C12(end-k)-C6(end-k));
        
        Mg25_s(end-k,r+1) = Mg25_s(end-k,r) + R(end-k,r+1)*((a25b*K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg25(end-k,r) - Mg25_s(end-k,r))*dt;
        Mg25(end-k,r+1) = tmp4 + tmp5 + tmp6 - M(end-k-1,r+1)*R(end-k,r+1)*((K_MgCa*a25b*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg25(end-k,r) - Mg25_s(end-k,r))*dt;
     end
     for k = 1:(r-p(r))/t_tstep-1;
        tmp4 = dt.*Mg26(end-k-1,r).*(C1(end-k)-C4(end-k)+C7(end-k)+C10(end-k));
        tmp5 = dt.*Mg26(end-k,r).*(C8(end-k)+C11(end-k)-C2(end-k)-C5(end-k)+1./dt);
        tmp6 = dt.*Mg26(end-k+1,r).*(C3(end-k)+C9(end-k)+C12(end-k)-C6(end-k));
        
        Mg26_s(end-k,r+1) = Mg26_s(end-k,r) + R(end-k,r+1)*((a26b*K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg26(end-k,r) - Mg26_s(end-k,r))*dt;
        Mg26(end-k,r+1) = tmp4 + tmp5 + tmp6 - M(end-k-1,r+1)*R(end-k,r+1)*((K_MgCa*a26b*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg26(end-k,r) - Mg26_s(end-k,r))*dt;
     end
     for k = 1:(r-p(r))/t_tstep-1;
         Mgtot(end-k,r+1) = Mg24(end-k,r+1)+Mg25(end-k,r+1)+Mg26(end-k,r+1);
         Mgtot_s(end-k,r+1) = Mg24_s(end-k,r+1)+Mg25_s(end-k,r+1)+Mg26_s(end-k,r+1);
         Rnet(end-k,r+1) = R(end-k,r+1)*((K_MgCa*Catot_s(end-k,r+1)/Catot(end-k,r+1))*Mg24(end-k,r) - Mg24_s(end-k,r))*dt;
         %R2624(end-k,r+1) = R(end-k,r+1)*((a26b*K_MgCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Mg26(end-k,r))
     end
  
        Mg24_s(end,r+1) = Mg24_s(end,r); % + R(end-k,r+1)*((K_MgCa_b*(Catot_s(end-1,r)/Catot(end-k,r)))*Mg24(end,r) - Mg24_s(end,r))*dt;
        Mg25_s(end,r+1) = Mg25_s(end,r); % + R(end-k,r+1)*((K_MgCa_b*a25c*(Catot_s(end-1,r)/Catot(end,r)))*Mg25(end,r) - Mg25_s(end,r))*dt;
        Mg26_s(end,r+1) = Mg26_s(end,r); % + R(end-k,r+1)*((K_MgCa_b*a26c*(Catot_s(end-1,r)/Catot(end,r)))*Mg26(end,r) - Mg26_s(end,r))*dt;
        Mgtot_s(end,r+1) = Mg24_s(end,r+1)+Mg25_s(end,r+1)+Mg26_s(end,r+1);

 % --------------------------------------------------------------------
 % --------------------------------------------------------------------
 % STRONTIUM ----------------------------------------------------------
    
    Sr86(end-(r-p(r))/t_tstep,r) = 16e-6; % + (r/length(time))*15/1000;                            %  concentration of Sr in the pore fluid at upper boundary in mol/m3 (1000 x mol/L)
    Sr87(end-(r-p(r))/t_tstep,r) = Sr86(end-(r-p(r))/t_tstep,r)*Sr8786SW;
    Sr88(end-(r-p(r))/t_tstep,r) = Sr86(end-(r-p(r))/t_tstep,r)*Sr8886SW;
    
    Srtot(end-(r-p(r))/t_tstep,r) = Sr86(end-(r-p(r))/t_tstep,r)+Sr87(end-(r-p(r))/t_tstep,r)+Sr88(end-(r-p(r))/t_tstep,r);
    
    Sr86_s(end-(r-p(r))/t_tstep,r) = Sr_solid;                    %  concentration of Sr in the solid at the upper boundary in mol/m3
    Sr87_s(end-(r-p(r))/t_tstep,r) = Sr86_s(end-(r-p(r))/t_tstep,r)*Sr8786sed;
    Sr88_s(end-(r-p(r))/t_tstep,r) = Sr86_s(end-(r-p(r))/t_tstep,r)*Sr8886sed;
    
%     for r = 11;
%         Sr86_s(end,r) = Sr_solid;
%         Sr87_s(end,r) = Sr86_s(end,r)*Sr8786sed;
%         Sr88_s(end,r) = Sr88_s(end,r)*Sr8886sed;
%     end
    
    
    Srtot_s(end-(r-p(r))/t_tstep,r) = Sr86_s(end-(r-p(r))/t_tstep,r)+Sr87_s(end-(r-p(r))/t_tstep,r)+Sr88_s(end-(r-p(r))/t_tstep,r);
    
    %  Lower boundary condition - here finite flu
    
    %Sr86_s(end,r+1) = Sr86_s(end,r);
    %Sr87_s(end,r+1) = Sr87_s(end,r);
    %Sr88_s(end,r+1) = Sr88_s(end,r);
    
    Rb_Sr = 0; 
    a87b = 1;
    a88b = 1;
    
    % Sr88(end-r)*(1-2*D86(end,r)*dt/(zed_dm1(end,r)^2)) + Sr88(end-1,r)*(2*D86(end,r)*dt/(zed_dm1(end,r)^2))
    
    %Sr86(end,r+1) = (2*D86(end,r)*dt/(zed_dm1(end,r)^2))*(Sr86(end-1,r)-Sr86(end,r))+Sr86(end,r) - Rb*dt*(2*D86(end,r)/zed_dm1(end,r) + dD_dz(end-1,r) + D86(end,r)*dpsi_dz(end-1,r)/psi(end,r) - w(end,r));
    %Sr87(end,r+1) = (2*D86(end,r)*dt/(zed_dm1(end,r)^2))*(Sr87(end-1,r)-Sr87(end,r))+Sr87(end,r) - a25b*Sr8786SW*Rb*dt*(2*D86(end,r)/zed_dm1(end,r) + dD_dz(end-1,r) + D86(end,r)*dpsi_dz(end-1,r)/psi(end,r) - w(end,r));
    %Sr88(end,r+1) = (2*D86(end,r)*dt/(zed_dm1(end,r)^2))*(Sr88(end-1,r)-Sr88(end,r))+Sr88(end,r) - a26b*Sr8886SW*Rb*dt*(2*D86(end,r)/zed_dm1(end,r) + dD_dz(end-1,r) + D86(end,r)*dpsi_dz(end-1,r)/psi(end,r) - w(end,r));
    
%     Sr86(end,r+1) = (2*D86(end,r)*dt/(zed_dm1(end,r)^2))*(Sr86(end-1,r)-Sr86(end,r))+Sr86(end,r) - Rb*dt; %*(2*D86(end,r)/zed_dm1(end,r) - w(end,r));
%     Sr87(end,r+1) = (2*D86(end,r)*dt/(zed_dm1(end,r)^2))*(Sr87(end-1,r)-Sr87(end,r))+Sr87(end,r) - a25b*Sr8786SW*Rb*dt; %*(2*D86(end,r)/zed_dm1(end,r) - w(end,r));
%     Sr88(end,r+1) = (2*D86(end,r)*dt/(zed_dm1(end,r)^2))*(Sr88(end-1,r)-Sr88(end,r))+Sr88(end,r) - a26b*Sr8886SW*Rb*dt; %*(2*D86(end,r)/zed_dm1(end,r) - w(end,r));
%     
    
    
    
    %Srtot_s(end,r+1) = Sr86_s(end,r+1)+Sr87_s(end,r+1)+Sr88_s(end,r+1);
    
    % zero flux
    Sr86(end,r+1) = (2*D86(end,r)*dt/(zed_dm1(end,r)^2))*(Sr86(end-1,r)-Sr86(end,r))+Sr86(end,r);
    Sr87(end,r+1) = (2*D86(end,r)*dt/(zed_dm1(end,r)^2))*(Sr87(end-1,r)-Sr87(end,r))+Sr87(end,r);
    Sr88(end,r+1) = (2*D86(end,r)*dt/(zed_dm1(end,r)^2))*(Sr88(end-1,r)-Sr88(end,r))+Sr88(end,r);
     
    Srtot(end,r+1) = Sr86(end,r+1) + Sr87(end,r+1) + Sr88(end,r+1);
    
% --------------------------STRONTIUM IN MODEL INTERIOR--------------------
% ------------------- top of sed column when new sed added ----------------

    for k = (r-p(r))/t_tstep-1; 
        
        tmp1 = dt.*Sr86(end-k-1,r).*(C13(end-k-1)-C4(end-k-1)+C25(end-k-1)+C16(end-k-1));
        tmp2 = dt.*Sr86(end-k-1,r).*(C26(end-k-1)+C17(end-k-1)-C14(end-k-1)-C5(end-k-1)+1./dt);
        tmp3 = dt.*Sr86(end-k,r).*(C15(end-k-1)+C27(end-k-1)+C18(end-k-1)-C6(end-k-1));
    
        Sr86_s(end-k-1,r+1) = Sr86_s(end-k-1,r) + R(end-k-1,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr86(end-k-1,r) - Sr86_s(end-k-1,r))*dt;
        Sr86(end-k-1,r+1) = tmp1 + tmp2 + tmp3 - M(end-k-1,r+1)*R(end-k-1,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr86(end-k-1,r) - Sr86_s(end-k-1,r))*dt;
    end 
    for k = (r-p(r))/t_tstep-1; 
        tmp1 = dt.*Sr87(end-k-1,r).*(C13(end-k-1)-C4(end-k-1)+C25(end-k-1)+C16(end-k-1));
        tmp2 = dt.*Sr87(end-k-1,r).*(C26(end-k-1)+C17(end-k-1)-C14(end-k-1)-C5(end-k-1)+1./dt);
        tmp3 = dt.*Sr87(end-k,r).*(C15(end-k-1)+C27(end-k-1)+C18(end-k-1)-C6(end-k-1));
        
        Sr87_s(end-k-1,r+1) = Sr87_s(end-k-1,r) + R(end-k-1,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr87(end-k-1,r) - Sr87_s(end-k-1,r))*dt;
        Sr87(end-k-1,r+1) = tmp1 + tmp2 + tmp3 - M(end-k-1,r+1)*R(end-k-1,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr87(end-k-1,r) - Sr87_s(end-k-1,r))*dt;
    end
    for k = (r-p(r))/t_tstep-1;       
        tmp1 = dt.*Sr88(end-k-1,r).*(C13(end-k-1)-C4(end-k-1)+C25(end-k-1)+C16(end-k-1));
        tmp2 = dt.*Sr88(end-k-1,r).*(C26(end-k-1)+C17(end-k-1)-C14(end-k-1)-C5(end-k-1)+1./dt);
        tmp3 = dt.*Sr88(end-k,r).*(C15(end-k-1)+C27(end-k-1)+C18(end-k-1)-C6(end-k-1));       
        
        Sr88_s(end-k-1,r+1) = Sr88_s(end-k-1,r) + R(end-k-1,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr88(end-k-1,r) - Sr88_s(end-k-1,r))*dt;  
        Sr88(end-k-1,r+1) = tmp1 + tmp2 + tmp3 - M(end-k-1,r+1)*R(end-k-1,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr88(end-k-1,r) - Sr88_s(end-k-1,r))*dt;      
    end  
    for k = (r-p(r))/t_tstep-1;
        Srtot(end-k-1,r+1) = Sr86(end-k-1,r+1)+Sr87(end-k-1,r+1)+Sr88(end-k-1,r+1);
        Srtot_s(end-k-1,r+1) = (Sr86_s(end-k-1,r+1)+Sr87_s(end-k-1,r+1)+Sr88_s(end-k-1,r+1));
        Srtot_s(end,r+1) = Srtot_s(end-1,r);
    end  
%  Equations for intermediate boxes
                                               %  March sediment layer deposition forward in time.
    
 %   if p(r) == 0;                                                           % if p(r) = 0, sediment is deposited

    for k = 1:(r-p(r))/t_tstep-1;
    tmp4 = dt.*Sr86(end-k-1,r).*(C13(end-k)-C4(end-k)+C25(end-k)+C16(end-k));
    tmp5 = dt.*Sr86(end-k,r).*(C26(end-k)+C17(end-k)-C14(end-k)-C5(end-k)+1./dt);
    tmp6 = dt.*Sr86(end-k+1,r).*(C15(end-k)+C27(end-k)+C18(end-k)-C6(end-k));
        
        Sr86_s(end-k,r+1) = Sr86_s(end-k,r) + R(end-k,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr86(end-k,r) - Sr86_s(end-k,r))*dt;
        Sr86(end-k,r+1) = tmp4 + tmp5 + tmp6 - M(end-k-1,r+1)*R(end-k,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr86(end-k,r) - Sr86_s(end-k,r))*dt; 
    end
     for k = 1:(r-p(r))/t_tstep-1;
        tmp4 = dt.*Sr87(end-k-1,r).*(C13(end-k)-C4(end-k)+C25(end-k)+C16(end-k));
        tmp5 = dt.*Sr87(end-k,r).*(C26(end-k)+C17(end-k)-C14(end-k)-C5(end-k)+1./dt);
        tmp6 = dt.*Sr87(end-k+1,r).*(C15(end-k)+C27(end-k)+C18(end-k)-C6(end-k));
        
        Sr87_s(end-k,r+1) = Sr87_s(end-k,r) + R(end-k,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr87(end-k,r) - Sr87_s(end-k,r))*dt;
        Sr87(end-k,r+1) = tmp4 + tmp5 + tmp6 - M(end-k-1,r+1)*R(end-k,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr87(end-k,r) - Sr87_s(end-k,r))*dt;
     end
     for k = 1:(r-p(r))/t_tstep-1;
        tmp4 = dt.*Sr88(end-k-1,r).*(C13(end-k)-C4(end-k)+C25(end-k)+C16(end-k));
        tmp5 = dt.*Sr88(end-k,r).*(C26(end-k)+C17(end-k)-C14(end-k)-C5(end-k)+1./dt);
        tmp6 = dt.*Sr88(end-k+1,r).*(C15(end-k)+C27(end-k)+C18(end-k)-C6(end-k));
        
        Sr88_s(end-k,r+1) = Sr88_s(end-k,r) + R(end-k,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr88(end-k,r) - Sr88_s(end-k,r))*dt;
        Sr88(end-k,r+1) = tmp4 + tmp5 + tmp6 - M(end-k-1,r+1)*R(end-k,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr88(end-k,r) - Sr88_s(end-k,r))*dt;
     end
     for k = 1:(r-p(r))/t_tstep-1;
         Srtot(end-k,r+1) = Sr86(end-k,r+1)+Sr87(end-k,r+1)+Sr88(end-k,r+1);
         Srtot_s(end-k,r+1) = Sr86_s(end-k,r+1)+Sr87_s(end-k,r+1)+Sr88_s(end-k,r+1);
         Rnet_Sr(end-k,r+1) = R(end-k,r+1)*((K_SrCa*990)*Sr86(end-k,r) - Sr86_s(end-k,r))*dt;
     end
     
        Sr86_s(end,r+1) = Sr86_s(end,r); % + R(end,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr86(end-k,r) - Sr86_s(end-k,r))*dt;
        Sr87_s(end,r+1) = Sr87_s(end,r); % + R(end,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr87(end-k,r) - Sr87_s(end-k,r))*dt;
        Sr88_s(end,r+1) = Sr88_s(end,r); % + R(end,r+1)*((K_SrCa*(Catot_s(end-k,r)/Catot(end-k,r)))*Sr88(end-k,r) - Sr88_s(end-k,r))*dt;
        Srtot_s(end,r+1) = Sr86_s(end,r+1)+Sr87_s(end,r+1)+Sr88_s(end,r+1);
        
% --------------------------------------------------------------------
% --------------------------------------------------------------------
%  CALCIUM -----------------------------------------------------------
         if r < 15*t_tstep
            Ca40(end-(r-p(r))/t_tstep,r) = 11e-3; %23e-3;
        elseif r < 96*t_tstep
            Ca40(end-(r-p(r))/t_tstep,r) = 11e-3; %23e-3; % - ((r-15*t_tstep)/(length(time))*7.5/1000);    
        else
            Ca40(end-(r-p(r))/t_tstep,r) = 11e-3; %38.9e-3 - ((0.91*r-25*t_tstep)/(length(time))*38.5/1000);    
        end  %  concentration of Mg in the pore fluid at upper boundary in mol/m3 (1000 x mol/L)

    Ca42(end-(r-p(r))/t_tstep,r) = Ca40(end-(r-p(r))/t_tstep,r)*Ca4240SW;
    Ca44(end-(r-p(r))/t_tstep,r) = Ca40(end-(r-p(r))/t_tstep,r)*Ca4440SW;
    
    Catot(end-(r-p(r))/t_tstep,r) = Ca40(end-(r-p(r))/t_tstep,r)+Ca42(end-(r-p(r))/t_tstep,r)+Ca44(end-(r-p(r))/t_tstep,r);
    
    CaSW(1,r) = Catot(end-(r-p(r))/t_tstep,r);
        
    Ca40_s(end-(r-p(r))/t_tstep,r) = Ca_solid;                    %  concentration of Sr in the solid at the upper boundary in mol/m3
    Ca42_s(end-(r-p(r))/t_tstep,r) = Ca40_s(end-(r-p(r))/t_tstep,r)*Ca4240sed;
    Ca44_s(end-(r-p(r))/t_tstep,r) = Ca40_s(end-(r-p(r))/t_tstep,r)*Ca4440sed;
    
    Catot_s(end-(r-p(r))/t_tstep,r) = Ca40_s(end-(r-p(r))/t_tstep,r)+Ca42_s(end-(r-p(r))/t_tstep,r)+Ca44_s(end-(r-p(r))/t_tstep,r);
    
    %  Lower boundary condition - here finite flux
    
    
    Rb_Ca = 0; 
    a42b = 1;
    a44b = 1;
    
    % Mg26(end-r)*(1-2*D24(end,r)*dt/(zed_dm1(end,r)^2)) + Mg26(end-1,r)*(2*D24(end,r)*dt/(zed_dm1(end,r)^2))
    
    %Sr86(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg24(end-1,r)-Mg24(end,r))+Mg24(end,r) - Rb*dt*(2*D24(end,r)/zed_dm1(end,r) + dD_dz(end-1,r) + D24(end,r)*dpsi_dz(end-1,r)/psi(end,r) - w(end,r));
    %Mg25(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg25(end-1,r)-Mg25(end,r))+Mg25(end,r) - a25b*Mg2524SW*Rb*dt*(2*D24(end,r)/zed_dm1(end,r) + dD_dz(end-1,r) + D24(end,r)*dpsi_dz(end-1,r)/psi(end,r) - w(end,r));
    %Mg26(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg26(end-1,r)-Mg26(end,r))+Mg26(end,r) - a26b*Mg2624SW*Rb*dt*(2*D24(end,r)/zed_dm1(end,r) + dD_dz(end-1,r) + D24(end,r)*dpsi_dz(end-1,r)/psi(end,r) - w(end,r));
    
%    Mg24(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg24(end-1,r)-Mg24(end,r))+Mg24(end,r) - Rb*dt; %*(2*D24(end,r)/zed_dm1(end,r) - w(end,r));
%    Mg25(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg25(end-1,r)-Mg25(end,r))+Mg25(end,r) - a25b*Mg2524SW*Rb*dt; %*(2*D24(end,r)/zed_dm1(end,r) - w(end,r));
%    Mg26(end,r+1) = (2*D24(end,r)*dt/(zed_dm1(end,r)^2))*(Mg26(end-1,r)-Mg26(end,r))+Mg26(end,r) - a26b*Mg2624SW*Rb*dt; %*(2*D24(end,r)/zed_dm1(end,r) - w(end,r));
%     
    %Mgtot_s(end,r+1) = Mg24_s(end,r+1)+Mg25_s(end,r+1)+Mg26_s(end,r+1);
    
    % zero flux
    
      if r < 70*t_tstep
            R(end,r+1) = 0;  
        else
            R(end,r+1) = 0; %1.25e-6; %0.45e-6; %1.75e-6; %0.45e-6; %0.95e-6; %1.75e-6;
      end 
    
    
    Ca40(end,r+1) = (2*D40(end,r)*dt/(zed_dm1(end,r)^2))*(Ca40(end-1,r)-Ca40(end,r))+Ca40(end,r) + R(end,r+1)*dt*M(end-1,r+1)*(Ca40_s(end,r) - (Ca40(end,r)/Catot(end,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa_b*(Mgtot(end,r)/Catot(end,r)) + K_SrCa*(Srtot(end,r)/Catot(end,r))));%;
    Ca42(end,r+1) = (2*D40(end,r)*dt/(zed_dm1(end,r)^2))*(Ca42(end-1,r)-Ca42(end,r))+Ca42(end,r) + R(end,r+1)*dt*M(end-1,r+1)*(Ca42_s(end,r) - (Ca42(end,r)/Catot(end,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa_b*(Mgtot(end,r)/Catot(end,r)) + K_SrCa*(Srtot(end,r)/Catot(end,r))));%;
    Ca44(end,r+1) = (2*D40(end,r)*dt/(zed_dm1(end,r)^2))*(Ca44(end-1,r)-Ca44(end,r))+Ca44(end,r) + R(end,r+1)*dt*M(end-1,r+1)*(Ca44_s(end,r) - (Ca44(end,r)/Catot(end,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa_b*(Mgtot(end,r)/Catot(end,r)) + K_SrCa*(Srtot(end,r)/Catot(end,r))));%;
     
    Catot(end,r+1) = Ca40(end,r+1) + Ca42(end,r+1) + Ca44(end,r+1);
    
    
% --------------------------CALCIUM IN MODEL INTERIOR--------------------
% ------------------- top of sed column when new sed added ----------------
    
    for k = (r-p(r))/t_tstep-1;
        
        tmp1 = dt.*Ca40(end-k-1,r).*(C19(end-k-1)-C4(end-k-1)+C28(end-k-1)+C22(end-k-1));
        tmp2 = dt.*Ca40(end-k-1,r).*(C29(end-k-1)+C23(end-k-1)-C20(end-k-1)-C5(end-k-1)+1./dt);
        tmp3 = dt.*Ca40(end-k,r).*(C21(end-k-1)+C30(end-k-1)+C24(end-k-1)-C6(end-k-1));
          
        Ca40_s(end-k-1,r+1) = Ca40_s(end-k-1,r) - R(end-k-1,r+1)*dt*(Ca40_s(end-k-1,r) - (Ca40(end-k-1,r)/Catot(end-k-1,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k-1,r)/Catot(end-k-1,r)) + K_SrCa*(Srtot(end-k-1,r)/Catot(end-k-1,r)))); %Catot_s(end-k-1,r)/(1+K_MgCa*(Mgtot(end-k-1,r)/Catot(end-k-1,r)) + K_SrCa*(Srtot(end-k-1,r)/Catot(end-k-1,r)))); %/(K_MgCa*Mg24(end-k-1,r)/Mg24_s(end-k-1,r))); %/Mg24_s(end-k-1,r))*(Mg24_s(end-k-1,r) - K_MgCa*1000*Mg24(end-k-1,r))*dt;   
        Ca40(end-k-1,r+1) = tmp1 + tmp2 + tmp3  + R(end-k-1,r+1)*dt*M(end-k-1,r+1)*(Ca40_s(end-k-1,r) - (Ca40(end-k-1,r)/Catot(end-k-1,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k-1,r)/Catot(end-k-1,r)) + K_SrCa*(Srtot(end-k-1,r)/Catot(end-k-1,r))));%(Ca40_s(end-k-1,r)/Mg24_s(end-k-1,r))*(Mg24_s(end-k-1,r) - K_MgCa*1000*Mg24(end-k-1,r))*dt;   
   
    end
    
    for k = (r-p(r))/t_tstep-1;
        
        tmp1 = dt.*Ca42(end-k-1,r).*(C19(end-k-1)-C4(end-k-1)+C28(end-k-1)+C22(end-k-1));
        tmp2 = dt.*Ca42(end-k-1,r).*(C29(end-k-1)+C23(end-k-1)-C20(end-k-1)-C5(end-k-1)+1./dt);
        tmp3 = dt.*Ca42(end-k,r).*(C21(end-k-1)+C30(end-k-1)+C24(end-k-1)-C6(end-k-1));
    
        Ca42_s(end-k-1,r+1) = Ca42_s(end-k-1,r) - R(end-k-1,r+1)*dt*(Ca42_s(end-k-1,r) - (Ca42(end-k-1,r)/Catot(end-k-1,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k-1,r)/Catot(end-k-1,r)) + K_SrCa*(Srtot(end-k-1,r)/Catot(end-k-1,r)))); %*(Ca42_s(end-k-1,r)/Mg24_s(end-k-1,r))*(Mg24_s(end-k-1,r) - K_MgCa*1000*Mg24(end-k-1,r))*dt;    %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt;   
        Ca42(end-k-1,r+1) = tmp1 + tmp2 + tmp3  + R(end-k-1,r+1)*dt*M(end-k-1,r+1)*(Ca42_s(end-k-1,r) - (Ca42(end-k-1,r)/Catot(end-k-1,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k-1,r)/Catot(end-k-1,r)) + K_SrCa*(Srtot(end-k-1,r)/Catot(end-k-1,r)))); %*(Ca42_s(end-k-1,r)/Mg24_s(end-k-1,r))*(Mg24_s(end-k-1,r) - K_MgCa*1000*Mg24(end-k-1,r))*dt;   %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt;
   
    end
    for k = (r-p(r))/t_tstep-1;
        
        tmp1 = dt.*Ca44(end-k-1,r).*(C19(end-k-1)-C4(end-k-1)+C28(end-k-1)+C22(end-k-1));
        tmp2 = dt.*Ca44(end-k-1,r).*(C29(end-k-1)+C23(end-k-1)-C20(end-k-1)-C5(end-k-1)+1./dt);
        tmp3 = dt.*Ca44(end-k,r).*(C21(end-k-1)+C30(end-k-1)+C24(end-k-1)-C6(end-k-1));
    
        Ca44_s(end-k-1,r+1) = Ca44_s(end-k-1,r) - R(end-k-1,r+1)*dt*(Ca44_s(end-k-1,r) - (Ca44(end-k-1,r)/Catot(end-k-1,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k-1,r)/Catot(end-k-1,r)) + K_SrCa*(Srtot(end-k-1,r)/Catot(end-k-1,r)))); %*(Ca44_s(end-k-1,r)/Mg24_s(end-k-1,r))*(Mg24_s(end-k-1,r) - K_MgCa*1000*Mg24(end-k-1,r))*dt;     %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt;   
        Ca44(end-k-1,r+1) = tmp1 + tmp2 + tmp3 + R(end-k-1,r+1)*dt*M(end-k-1,r+1)*(Ca44_s(end-k-1,r) - (Ca44(end-k-1,r)/Catot(end-k-1,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k-1,r)/Catot(end-k-1,r)) + K_SrCa*(Srtot(end-k-1,r)/Catot(end-k-1,r)))); %*(Ca44_s(end-k-1,r)/Mg24_s(end-k-1,r))*(Mg24_s(end-k-1,r) - K_MgCa*1000*Mg24(end-k-1,r))*dt; %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt;
    end
    
    for k = (r-p(r))/t_tstep-1;
        Catot(end-k-1,r+1) = Ca40(end-k-1,r+1)+Ca42(end-k-1,r+1)+Ca44(end-k-1,r+1);
        Catot_s(end-k-1,r+1) = (Ca40_s(end-k-1,r+1)+Ca42_s(end-k-1,r+1)+Ca44_s(end-k-1,r+1));
    end  
    
    
    %  Equations for intermediate boxes
    
    for k = 1:(r-p(r))/t_tstep-1;
        tmp4 = dt.*Ca40(end-k-1,r).*(C19(end-k)-C4(end-k)+C28(end-k)+C22(end-k));
        tmp5 = dt.*Ca40(end-k,r).*(C29(end-k)+C23(end-k)-C20(end-k)-C5(end-k)+1./dt);
        tmp6 = dt.*Ca40(end-k+1,r).*(C21(end-k)+C30(end-k)+C24(end-k)-C6(end-k));
                
        Ca40_s(end-k,r+1) = Ca40_s(end-k,r)  - R(end-k,r+1)*dt*(Ca40_s(end-k,r) - (Ca40(end-k,r)/Catot(end-k,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k,r)/Catot(end-k,r)) + K_SrCa*(Srtot(end-k,r)/Catot(end-k,r)))); %*(Ca40_s(end-k,r)/Mg24_s(end-k,r))*(Mg24_s(end-k,r) - K_MgCa*1000*Mg24(end-k,r))*dt;     %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt;   
        Ca40(end-k,r+1) = tmp4 + tmp5 + tmp6  + R(end-k,r+1)*dt*M(end-k-1,r+1)*(Ca40_s(end-k,r) - (Ca40(end-k,r)/Catot(end-k,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k,r)/Catot(end-k,r)) + K_SrCa*(Srtot(end-k,r)/Catot(end-k,r))));%*(Ca40_s(end-k,r)/Mg24_s(end-k,r))*(Mgtot_s(end-k,r) - K_MgCa*1000*Mg24(end-k,r))*dt; %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt;
     end
     for k = 1:(r-p(r))/t_tstep-1;
        tmp4 = dt.*Ca42(end-k-1,r).*(C19(end-k)-C4(end-k)+C28(end-k)+C22(end-k));
        tmp5 = dt.*Ca42(end-k,r).*(C29(end-k)+C23(end-k)-C20(end-k)-C5(end-k)+1./dt);
        tmp6 = dt.*Ca42(end-k+1,r).*(C21(end-k)+C30(end-k)+C24(end-k)-C6(end-k));
        
        Ca42_s(end-k,r+1) = Ca42_s(end-k,r)  - R(end-k,r+1)*dt*(Ca42_s(end-k,r) - (Ca42(end-k,r)/Catot(end-k,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k,r)/Catot(end-k,r)) + K_SrCa*(Srtot(end-k,r)/Catot(end-k,r))));%*(Ca42_s(end-k,r)/Mg24_s(end-k,r))*(Mg24_s(end-k,r) - K_MgCa*1000*Mg24(end-k,r))*dt;     %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt;   
        Ca42(end-k,r+1) = tmp4 + tmp5 + tmp6  + R(end-k,r+1)*dt*M(end-k-1,r+1)*(Ca42_s(end-k,r) - (Ca42(end-k,r)/Catot(end-k,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k,r)/Catot(end-k,r)) + K_SrCa*(Srtot(end-k,r)/Catot(end-k,r))));%*(Ca42_s(end-k,r)/Mg24_s(end-k,r))*(Mg24_s(end-k,r) - K_MgCa*1000*Mg24(end-k,r))*dt;  %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt; 
     end
     for k = 1:(r-p(r))/t_tstep-1;
        tmp4 = dt.*Ca44(end-k-1,r).*(C19(end-k)-C4(end-k)+C28(end-k)+C22(end-k));
        tmp5 = dt.*Ca44(end-k,r).*(C29(end-k)+C23(end-k)-C20(end-k)-C5(end-k)+1./dt);
        tmp6 = dt.*Ca44(end-k+1,r).*(C21(end-k)+C30(end-k)+C24(end-k)-C6(end-k));
        
        Ca44_s(end-k,r+1) = Ca44_s(end-k,r)  - R(end-k,r+1)*dt*(Ca44_s(end-k,r) - (Ca44(end-k,r)/Catot(end-k,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k,r)/Catot(end-k,r)) + K_SrCa*(Srtot(end-k,r)/Catot(end-k,r))));%*(Ca44_s(end-k,r)/Mg24_s(end-k,r))*(Mg24_s(end-k,r) - K_MgCa*1000*Mg24(end-k,r))*dt;     %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt;   
        Ca44(end-k,r+1) = tmp4 + tmp5 + tmp6  + R(end-k,r+1)*dt*M(end-k-1,r+1)*(Ca44_s(end-k,r) - (Ca44(end-k,r)/Catot(end-k,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa*(Mgtot(end-k,r)/Catot(end-k,r)) + K_SrCa*(Srtot(end-k,r)/Catot(end-k,r)))); %*(Ca44_s(end-k,r)/Mg24_s(end-k,r))*(Mg24_s(end-k,r) - K_MgCa*1000*Mg24(end-k,r))*dt;  %R(end-k-1,r+1)*(Srtot_s(end-k,r) + Mgtot_s(end-k,r) - K_SrCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Sr86(end-k,r) - K_MgCa*Ca40_s(end-k,r)/Ca40(end-k,r)*Mg24(end-k,r))*dt;
     end
    
     for k = 1:(r-p(r))/t_tstep-1;
         Catot(end-k,r+1) = Ca40(end-k,r+1)+Ca42(end-k,r+1)+Ca44(end-k,r+1);
         Catot_s(end-k,r+1) = Ca40_s(end-k,r+1)+Ca42_s(end-k,r+1)+Ca44_s(end-k,r+1);
     end
     
        Ca40_s(end,r+1) = Ca40_s(end,r); % - R(end-k,r+1)*dt*(Ca40_s(end,r) - (Ca40(end,r)/Catot(end,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa_b*(Mgtot(end,r)/Catot(end,r)) + K_SrCa*(Srtot(end,r)/Catot(end,r)))); %*(Ca40_s(end-k,r)/Mg24_s(end-k,r))*(Mg24_s(end-k,r) - K_MgCa*1000*Mg24(end-k,r))*dt;     
        Ca42_s(end,r+1) = Ca42_s(end,r); % - R(end-k,r+1)*dt*(Ca42_s(end,r) - (Ca42(end,r)/Catot(end,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa_b*(Mgtot(end,r)/Catot(end,r)) + K_SrCa*(Srtot(end,r)/Catot(end,r))));%*(Ca42_s(end-k,r)/Mg24_s(end-k,r))*(Mg24_s(end-k,r) - K_MgCa*1000*Mg24(end-k,r))*dt;     
        Ca44_s(end,r+1) = Ca44_s(end,r); % - R(end-k,r+1)*dt*(Ca44_s(end,r) - (Ca44(end,r)/Catot(end,r))*(Cat_solid+Mgt_solid+Srt_solid)/(1+K_MgCa_b*(Mgtot(end,r)/Catot(end,r)) + K_SrCa*(Srtot(end,r)/Catot(end,r))));%*(Ca44_s(end-k,r)/Mg24_s(end-k,r))*(Mg24_s(end-k,r) - K_MgCa*1000*Mg24(end-k,r))*dt;     
        Catot_s(end,r+1) = Ca40_s(end,r+1)+Ca42_s(end,r+1)+Ca44_s(end,r+1);
     %---------------------------------------------------------------------
            
end
%%

fcocco = 0.4;
dforam = -4.65;

for r = 1:length(depth);
    for k = 1:length(depth(:,1))+1;
    d26Mg(k,r) = (Mg26(k,r)./Mg24(k,r)./Mg2624STD-1)*1000;
    d26Mg_s(k,r) = (Mg26_s(k,r)./Mg24_s(k,r)./Mg2624STD-1)*1000;
    Mgtotal_s(k,r) = Mgtot_s(k,r)*fcocco + (1-fcocco)*42e-3;
    d26Mg_stot(k,r) = d26Mg_s(k,r)*(Mgtot_s(k,r)/Mgtotal_s(k,r)) + (1-Mgtot_s(k,r)/(Mgtotal_s(k,r)))*dforam;
    d44Ca(k,r) = (Ca44(k,r)./Ca40(k,r)./Ca4440STD-1)*1000;
    d44Ca_s(k,r) = (Ca44_s(k,r)./Ca40_s(k,r)./Ca4440STD-1)*1000;
    d87Sr(k,r) = (Sr87(k,r)./Sr86(k,r));
    d87Sr_s(k,r) = (Sr87_s(k,r)./Sr86_s(k,r));
    end
end



%%

figure(1)
plot((R(2:end,end-1)./R(3,end-1)),depth(:,end-1),'*','Linewidth',3);
hold on;
set(gca,'YDir','reverse');
xlabel('Rate','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: re-crystallization rate','Fontsize',18);
ylim([0 1000]);

figure(2)
plot(1000*Mgtot(3:end,end-1),depth(1:end-1,end-1),'-r');
hold on
plot(1000*Mgtot_s(2:end,end-1),depth(:,end-1),'or');
plot(Mgdepth(:),dep3(:),'ok');
set(gca,'YDir','reverse');
xlabel('[Mg] (mM)','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: [Mg] vs depth','Fontsize',18);
ylim([0 1000]);

figure(3)
plot(1000*Mgtot_s(2:end,end-20)./Catot_s(2:end,end-20),depth(:,end-20),'oc');
hold on;
plot(1000*Mgtotal_s(2:end,end-20)./Catot_s(2:end,end-20),depth(:,end-20),'or');
plot(Mgdepth_sDL(:),dep5(:),'r+');
plot(Mgdepth_sHS(:),dep6(:),'g+');
set(gca,'YDir','reverse');
xlabel('[Mg/Ca] sediment','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: [Mg/Ca] vs depth','Fontsize',18);
ylim([0 1000]);

figure(4)
subplot(2,1,1)
plot(d26Mg(2:end,end-1),depth(:,end-1),'og');
hold on;
plot(delta26pw(:),dep2(:),'ok');
%plot(d26Mg_s(2:end,end),depth(:,end-1),'o');
set(gca,'YDir','reverse');
xlabel('d26Mg','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: d26Mg vs depth','Fontsize',18);
ylim([0 1000]);
xlim([-1 0]);

subplot(2,1,2)
plot(d26Mg_s(2:end,end-1),depth(:,end-1),'-');
hold on;
plot(d26Mg_stot(2:end,end-1),depth(:,end-1),'or');
plot(d26Mgdata_s(:),dep4(:),'ok');
set(gca,'YDir','reverse');
xlabel('d26Mg','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: d26Mg vs depth','Fontsize',18);
ylim([0 1000]);
xlim([-5.5 -3]);

figure(5)
plot(d44Ca(2:end,end),depth(:,end-1),'og');
hold on;
%plot(d44Ca_s(2:end,end),depth(:,end-1),'o');
plot(d44Cadata(:),dep3(:),'ok');
set(gca,'YDir','reverse');
xlabel('d44Ca','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: d44Ca vs depth','Fontsize',18);
ylim([0 1000]);

figure(6)
plot(1000*Catot(2:end,end-1),depth(:,end-1),'og');
hold on
plot(Cadepth(:),dep3(:),'ok');
%plot(1000*Cadepth(:),depth(:,end-1),'o');
set(gca,'YDir','reverse');
xlabel('[Ca] (mM)','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: [Ca] vs depth','Fontsize',18);
ylim([0 1000]);

figure(7)
plot(d87Sr(2:end,end),depth(:,end-1),'og');
hold on;
plot(d87Sr_s(2:end,end),depth(:,end-1),'o');
set(gca,'YDir','reverse');
xlabel('8786Sr','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: 8786Sr vs depth','Fontsize',18);
ylim([0 1000]);

figure(8)
plot(1000*Srtot_s(2:end,end-1)./Catot_s(2:end,end-1),depth(:,end-1),'o');
hold on;
plot(Srdepth_sDL(:),dep5(:),'r+');
plot(Srdepth_sHS(:),dep6(:),'g+');
ylim([0 1000]);
set(gca,'YDir','reverse');
xlabel('[Sr/Ca] (mmol/mol)','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: [Sr/Ca] vs depth','Fontsize',18);
ylim([0 1000]);

figure(9)
plot(1e6*Srtot(2:end,end-35),depth(:,end-35),'og');
hold on
plot(Srdepth(:),dep3(:),'ok');
%plot(1000*Srtot_s(2:end,end-1),depth(:,end-1),'o');
set(gca,'YDir','reverse');
xlabel('[Sr] (uM)','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: [Sr] vs depth','Fontsize',18);
ylim([0 1000]);
%
figure(10)
plot(44.7-time/1e6,1e3*CaSW(1,:),'og');
hold on
plot(44.7-time/1e6,1e3*MgSW(1,:),'or');
plot(time2,Mgtime(:),'ok');
set(gca,'XDir','reverse');


figure(11)
plot(1000*Mgtot_s(2:end,end-35)./Catot_s(2:end,end-35),1000*Srtot_s(2:end,end-1)./Catot_s(2:end,end-35),'og');
hold on;
plot(1000*Mgtotal_s(2:end,end-35)./Catot_s(2:end,end-35),1000*Srtot_s(2:end,end-1)./Catot_s(2:end,end-35),'ro');
plot(Mgdepth_sHS(:),Srdepth_sHS(:),'ok');
xlabel('Mg/Ca carb','Fontsize',18);
ylabel('Sr/Ca carb','Fontsize',18);
title('Site 807: Mg/Ca vs Sr/Ca','Fontsize',18);

figure(12)
plot(1000*Mgtot_s(2:end,end-35)./Catot_s(2:end,end-35),d26Mg_s(2:end,end-35),'og');
hold on;
plot(1000*Mgtotal_s(2:end,end-35)./Catot_s(2:end,end-35),d26Mg_stot(2:end,end-35),'ro');
plot(Mgdepth_sHS(:),d26Mgdata_s(:),'ok');
xlabel('Mg/Ca carb','Fontsize',18);
ylabel('d26Mg (per mil)','Fontsize',18);
title('Site 807: Mg/Ca vs d26Mg','Fontsize',18);
ylim([-5.5 -3.5]);

figure(13)
plot(psi(:,end-1),depth(:,end-1),'*','Linewidth',3);
hold on;
set(gca,'YDir','reverse');
xlabel('Rate','Fontsize',18);
ylabel('depth (m)','Fontsize',18);
title('Site 807: re-crystallization rate','Fontsize',18);
ylim([0 1000]);


