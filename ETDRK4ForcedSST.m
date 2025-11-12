clear

script_dir = fileparts(mfilename('fullpath'));
addpath(genpath(script_dir));

%extract parameter bf from SLURM job

bfValuesLg = [2.0 3.0 4.0 5.0 6.0 7.0 8.0 9.0 10.0 13.0 15.0 16.0 17.0 18.0];
bfValues = linspace(0.001,0.01,12);
bfValues = [bfValues 0.25 0.5 1.0 bfValuesLg];



loadIC_flag = 1;  %SET THIS TO 1 for loading existing forced IC, 0 to run from E = 0
loadCheckpoint_Flag = 0; %SET T0 1 skip IC and resume post IC state from storage, 0 to not


L = 10.0; %lengthscale of the largest eddies
Re_bTARGET = 100.0;
deltaTstarET_Target = 200.0; %how long to run ET after ET is initialized.
storageInterval = 0.2;
% Get task ID from SLURM and thereby buoyancy frequency "bf"
task_id = str2double(getenv('SLURM_ARRAY_TASK_ID'));
bf = bfValues(task_id); %buoyancy frequency "N" in papers.
param = bf;
% Ensure task_id is within the bounds of bfValues
if task_id < 1 || task_id > length(bfValues)
    error('task_id is out of bounds for bfValues.');
end

output_dir = sprintf('results/param_%g', param);
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end
cd(output_dir);
if isfile(sprintf('checkpoint.mat'))
	if loadCheckpoint_Flag == 1
	disp('checkpoint file exists and will be loaded')
	elseif loadCheckpoint_Flag == 0
		delete('checkpoint*.mat')
		disp('checkpoint file exists and was reset')
	end
end


fprintf('Running SLURM task %d with parameter bf = %.3f\n', task_id, bf);

%begin local code

if bf< 1 && bf > 0.0
     Re_taylor = 400.0*(2); Re_l = Re_taylor^2.0 *3.0/20.0;
else
      Re_taylor = 400.0*(1+sqrt(sqrt(bf))); Re_l = Re_taylor^2.0 *3.0/20.0;
      ReCorrector = 0.0000047220*bf^4.0-0.0010379*bf^3.0+0.0938686817*bf^2.0 ...
             +1.6641001561*bf-0.9318513730;
      Re_l = Re_l*ReCorrector
      if bf<7.0
	      Re_l = Re_l*5.0;
      end

end

termFlag = 0;
NotintegerVal = 0.0;
    
     
     
     eta = Re_l^(-3.0/4.0)* L;
     nu = 0.05;
     
     epzilon = nu^3.0/(eta^4.0);
    
     %t = 0.0;
     sigma = 2.0;
    
     kEta = 1./eta;
    
     
   
 %    Pr = 1000.0;
 Pr = str2double(getenv('Pr'));
 %Pr = cast(Pr, 'int32');
 disp(['Running job with Pr = ', num2str(Pr)]);
     D = nu/Pr;

     
     K0 = 0.01; %manual choice will give 148 kVals
     du = 10.0^(1.0/17.0);

     kVals(1) = K0;
     K0minus1 = K0/du;
     
     kValsExtended(1)=K0/du;
     kValsExtended(2) = K0;
     y = 2; 
       while (kVals(y-1)< (10.0*kEta*sqrt(Pr) ) )
        %if(kVals(y-1)<100)||(kVals(y-1)>kEta*sqrt(Pr))
        kVals(y) = du*kVals(y-1);
        %else
       %     kVals(y) = kVals(y-1)+(kVals(y-1)-kVals(y-2));
      %  end
        kValsExtended(y+1) = kVals(y);
        y = y+1;
       end
       kValsExtended(y+1) = du*kVals(y-1); 

     lengthKvals = length(kVals)
     kLength = length(kVals)
     kValsComputed = kVals;
    % [qjMin,qjMax] = triadBoundaries(kVals,lengthKvals); %finds the qj values for kj and pj that satisfy domain condition
 for kj = 1:kLength
        k = kVals(kj);

        fl(kj) = ( k*L/ (((k*L)^1.5+1.5-sigma/4.0)^(2.0/3.0)) )^(5.0/3.0+sigma);
        fEta(kj) = exp(-5.3*(((k*eta)^4.0+0.4^4.0)^(1.0/4.0)-0.4));

        %E= K0*k.^(-5/3)*epzilon^(2/3).*fl(k).*fEta(k*eta);
        E(kj)=  k^(-5.0/3.0) *fl(kj)*fEta(kj);

 end 

     c01 = epzilon^(1./3.) / (2.*nu*trapezoidalIntegration(kVals,kVals.^2.*E));
     c0 = epzilon^(1./3.) / (2.*nu*trapz(kVals,kVals.^2.*E));
     epsTest = 2*nu*trapezoidalIntegration(kVals,kVals.^2.*E*epzilon^(2./3.)*c0);

      E = c0*epzilon^(2./3.)*E;

  KE0 = 0.5*trapezoidalIntegration(kVals,E);

     TauL = KE0/epzilon; %eddy turnover time

     TauEta = (nu/epzilon)^0.5 ;
     TauL2 = TauEta*Re_l^0.5;
     TauL0 = TauL;
 NtauInv = 0.0 ; 
Froude = KE0/(epzilon*bf);
 deltaTL = TauL/1000.0;
ExtForcing = getForcing(kVals,E,eta,nu);
E0backup = E;
 
 steadyICreached = 0;
 if isfile(sprintf('ESSIC.mat'))
        load('ESSIC.mat')
	if isreal(E) && length(E) == kLength 
		if exist('t','var')
			t0 = t;
		elseif exist('t0','var')
			t = t0;
		else
			disp('error, no t or t0 exists')
		end
        tStar0=t0/TauL0
        if tStar0>=29.95
        disp('Steady state E file exists and will be loaded')
        loadIC_flag = 1;
	steadyICreached =1;
	elseif tStar0<29.95
	disp('E IC exists but needs to run longer to steady state')
	loadIC_flag = 1;
	steadyICreached = 0;
	end
	else
		if length(E) ~= kLength
		disp('alert, kLength error from loading')
		end
	disp('Steady state E file DNE or imaginary #, set E = 0')
                loadIC_flag = 0;
                tStar0 = 0.0;
		E= E0backup;
		 kVals = kValsComputed; %restore kVals is were overwritten by load.
                t = 0.0;

	end

else	
                disp('Steady state E file DNE')
                loadIC_flag = 0;
		tStar0 = 0.0;
		kVals = kValsComputed; %restore kVals is were overwritten by load.
		t = 0;
end
 
  
     
 E = E*0.0;

     ET = 0.0;
     F = E*0.0;
     EHdir = E*0.0;%isotropic ic
     EHpol = E*0.0;%isotropic ic
     ETH = E*0.0; %isotropic ic

     %need to define CFL

     A1 = 0.355;
     A3 = 1.3;

     kB = sqrt(Pr)*kEta;


     deltaT_Eta = TauEta/21.0;

     % deltaT = minval( (/ deltaT_Eta,TauL/1000.0,0.5/N/20. , 0.50/) ); %active case
     deltaT = min([ deltaT_Eta,TauL/1000.0, 0.50] ); %passive case
     %check explicit timestepping stability for all k^2*D
     c_10=2*max(kVals)^2.0*D;
     ratio = 2/(deltaT*c_10)
     if (ratio>=1.0)
         disp('unstable')
     end
     dt =([deltaT*0.0,  deltaT*0.5 , deltaT*0.5 , deltaT*1.0]); %rk timesteps



 Enew = E;
     EHdirNew = EHdir;
     EHpolNew = EHpol;
     ETHnew = ETH;
     ETnew = ET;
     Fnew = F;
     passiveICtrigger = 1;
    
     uuTEST = 0.0*E;
 

      storeCount = 0;

   
    
     NotintegerVal = 0.2;
     timesteps = 0;
     tStar = 0.0;



[weight,ySquaredAvg,triadFlag,outsideCutCell,insideCutCell,CxVals,CyVals,Q11]=midpoint2dShoelace(kVals);


%%


qjMin = 0.0;
qjMax = 0.0;

%subscripts _1, _4 refer to ODE 1 and 4 respecively
h = 1.0/c_10 *20.0;  %dt
N = length(kVals); %number of kVals



%begin ETDRK4 coefficient calcs\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
v_1 = 0.0; %moving initial condition to fourier space

[EX1_1,EX2_1,Q_1,f1_1,f2_1,f3_1]= ETDRKcoefficients(-2.0*kVals.^2*nu,kVals,h);


tStarMax = 30.0;  %run forcing for tStarMax = t0* before scalar introduction
tmax = tStarMax*TauL0; nmax = round(tmax/h); nplt = floor((tmax/100)/h);

HPOL = 0.*E;
HDIR = 0.*E;
HT = 0.*E;

nPrint = 1;
t0 = 0.0;
if loadIC_flag
    load('ESSIC.mat')
    if kLength ~= length(E)
	    disp('loaded E length does not match kLength!!!')
	    kLoadedLength = length(E)
	    disp('Length of expected kLength was: ')
	    kLength
    end
    v_1 = E;
    Enew = E;
    if steadyICreached == 0
if ( t0/TauL0 < tStarMax )
	tStarMax = tStarMax - t0/TauL0; %compute remaining tStar to run to get to target E0.
tmax = tStarMax*TauL0; nmax = round(tmax/h); nplt = floor((tmax/100)/h);

end
    end
    
end
if (loadIC_flag == 0 ) | (steadyICreached == 0) %run E to steady before scalar run!
%//////////////////////////////////////////////////////////////
disp('iterating E IC to steady state from t = ')

t0
E
nmax
for n = 1:nmax
t = t0+n*h; %increment time

 mu= getMu(E,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;

%prepare H (preparation H)

%[HDIR,HPOL,HT] = getHvals(kLength,E,ET,EHdir,EHpol,ETH);

  KE = 0.5*trapezoidalIntegration(kVals,E);
  epzilon = 2*nu*trapz(kVals,kVals.^2.*Enew);
 % Froude = KE/epzilon/bf;



for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl);
          [forcing,res,percentRes] = MidpointForSSIC(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,E,F,ET,mu1,mu3,t,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing);
          residuals(kj) = res;
          percentResiduals(kj) = percentRes;

Nv_1(kj) = forcing(1); %nonlin term before first substep.

end


a_1 = EX2_1.*v_1 + Q_1.*Nv_1;  %first substep solution E.
Enew = a_1;


 mu= getMu(a_1,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;


for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl);
          forcing = MidpointForSSIC(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,Enew,Fnew,ETnew,mu1,mu3,t+h/2.0,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing);
Na_1(kj) = forcing(1); %nonlin term before second substep.

end
%Na = g.*fft(real(ifft(a)).^2); %nonlin term at first substep a
b_1 = EX2_1.*v_1 + Q_1.*Na_1; %second substep
Enew = b_1;

mu= getMu(Enew,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;


for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl); 
          forcing = MidpointForSSIC(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,Enew,Fnew,ETnew,mu1,mu3,t+h/2.0,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing);
Nb_1(kj) = forcing(1); %nonlin term before second substep.

end
%Nb = g.*fft(real(ifft(b)).^2); %nonlin term at second substep b
c_1 = EX2_1.*a_1 + Q_1.*(2.0*Nb_1-Nv_1); %third substep
Enew = c_1;

            mu= getMu(Enew,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;
           
for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl);
          forcing = MidpointForSSIC(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,Enew,Fnew,ETnew,mu1,mu3,t+h,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing);
Nc_1(kj) = forcing(1); %nonlin term before second substep.
end
%Nc = g.*fft(real(ifft(c)).^2); %nonlin term at third substep
v_1 = EX1_1.*v_1 + Nv_1.*f1_1 + 2.0*(Na_1+Nb_1).*f2_1 + Nc_1.*f3_1; %full step

E = v_1;

if ( t/TauL0 <= tStar0+nPrint*0.1 ) && ( (t+h)/TauL0 >= tStar0+nPrint*0.1 )
    nPrint = nPrint + 1;
    Re_l = KE^2.0/epzilon/nu
    tStar = t/TauL0
    t
    save('ESSIC.mat','E','kVals','t0','t')


%u = real(ifft(v)); %pass back to physical space (this problem only)

end

tStar = t/TauL0;





end
t0 = t;
save('ESSIC.mat','E','kVals','t0','t')
end
%%

%[volume,weight] = getVolumes(kVals,kValsExtended,kLength);

disp('Begin scalar initialization')
BuoyancyRe = 1.0E16; %arbitary absurdly high number
%subscripts _1, _4 refer to ODE 1 and 4 respecively
h = 1.0/c_10 *10;  %dt
N = length(kVals); %number of kVals
%x = 32*pi*(1:N)/N;

counter = 0;
%begin ETDRK4 coefficient calcs\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
v_1 = E; %moving initial condition to fourier space
v_2 = E*0.0;
v_3 = E*0.0;
v_4 = E; %ET(t=0) = E
v_5 = E*0.0;
v_6 = E*0.0;

[EX1_1,EX2_1,Q_1,f1_1,f2_1,f3_1]= ETDRKcoefficients(-2.0*kVals.^2*nu,kVals,h);
[EX1_2,EX2_2,Q_2,f1_2,f2_2,f3_2]= ETDRKcoefficients(-2.0*kVals.^2*nu,kVals,h);
[EX1_3,EX2_3,Q_3,f1_3,f2_3,f3_3]= ETDRKcoefficients(-2.0*kVals.^2*nu,kVals,h);
[EX1_4,EX2_4,Q_4,f1_4,f2_4,f3_4]= ETDRKcoefficients(-2.0*kVals.^2*D,kVals,h);
[EX1_5,EX2_5,Q_5,f1_5,f2_5,f3_5]= ETDRKcoefficients(-2.0*kVals.^2*D,kVals,h);
[EX1_6,EX2_6,Q_6,f1_6,f2_6,f3_6]= ETDRKcoefficients(-1.0*kVals.^2*(D+nu),kVals,h);



tStarMax = deltaTstarET_Target; 
tmax = tStarMax*TauL0;
nmax = round(tmax/h); nplt = floor((tmax/100)/h);

HPOL = 0.*E;
HDIR = 0.*E;
HT = 0.*E;
Froude = KE0/(epzilon*bf);



ETnew = v_4;
ET = v_4;


%save('checkpoint.mat','v_1','v_2','v_3','v_4','v_5','v_6','t','tStar')
if loadCheckpoint_Flag == 0
    t0Star = round(t0/TauL0);
    nPrint = 1;
%//////////////////////////////////////////////////////////////
for n = 1:nmax
t = t0+n*h; %increment time

 mu= getMu(E,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;

%prepare H (preparation H)

[HDIR,HPOL,HT] = getHvals(kLength,E,ET,EHdir,EHpol,ETH);

  KE = 0.5*trapezoidalIntegration(kVals,E);
  epzilon = 2*nu*trapz(kVals,kVals.^2.*E);
  Froude = KE/epzilon/bf;



for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl);
          [forcing,res,percentRes] = TwoD_MidpointTest(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,E,F,ET,mu1,mu3,t,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing,t0);
          residuals(kj) = res;
          percentResiduals(kj) = percentRes;

Nv_1(kj) = forcing(1); %nonlin term before first substep.
Nv_2(kj) = forcing(2);
Nv_3(kj) = forcing(3);
Nv_4(kj) = forcing(4); %nonlin term before first substep for ET
Nv_5(kj) = forcing(5);
Nv_6(kj) = forcing(6);
end


a_1 = EX2_1.*v_1 + Q_1.*Nv_1;  %first substep solution E.
Enew = a_1;
a_2 = EX2_2.*v_2 + Q_2.*Nv_2;  %first substep solution EHdir.
EHdirNew = a_2;
a_3 = EX2_3.*v_3 + Q_3.*Nv_3;  %first substep solution EHpol.
EHpolNew = a_3;
a_4 = EX2_4.*v_4 + Q_4.*Nv_4;  %first substep solution ET.
ETnew = a_4;
a_5 = EX2_5.*v_5 + Q_5.*Nv_5;  %first substep solution ETH.
ETHnew = a_5;
a_6 = EX2_6.*v_6 + Q_6.*Nv_6;  %first substep solution F.
Fnew = a_6;



 mu= getMu(a_1,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;


[HDIR,HPOL,HT] = getHvals(kLength,Enew,ETnew,EHdirNew,EHpolNew,ETHnew);


for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl);
          forcing = TwoD_MidpointTest(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,Enew,Fnew,ETnew,mu1,mu3,t+h/2.0,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing,t0);
Na_1(kj) = forcing(1); %nonlin term before second substep.
Na_2(kj) = forcing(2); %nonlin term before second substep.
Na_3(kj) = forcing(3); %nonlin term before second substep.
Na_4(kj) = forcing(4); %nonlin term before second substep.
Na_5(kj) = forcing(5); %nonlin term before second substep.
Na_6(kj) = forcing(6); %nonlin term before second substep.
end
%Na = g.*fft(real(ifft(a)).^2); %nonlin term at first substep a
b_1 = EX2_1.*v_1 + Q_1.*Na_1; %second substep
Enew = b_1;
b_2 = EX2_2.*v_2 + Q_2.*Na_2;
EHdirNew = b_2;
b_3 = EX2_3.*v_3 + Q_3.*Na_3; %second substep
EHpolNew = b_3;
b_4 = EX2_4.*v_4 + Q_4.*Na_4; %second substep
ETnew = b_4;
b_5 = EX2_5.*v_5 + Q_5.*Na_5; %second substep
ETHnew = b_5;
b_6 = EX2_6.*v_6 + Q_6.*Na_6; %second substep
Fnew = b_6;

mu= getMu(Enew,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;

[HDIR,HPOL,HT] = getHvals(kLength,Enew,ETnew,EHdirNew,EHpolNew,ETHnew);

for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl); 
          forcing = TwoD_MidpointTest(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,Enew,Fnew,ETnew,mu1,mu3,t+h/2.0,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing,t0);
Nb_1(kj) = forcing(1); %nonlin term before second substep.
Nb_2(kj) = forcing(2); %nonlin term before second substep.
Nb_3(kj) = forcing(3); %nonlin term before second substep.
Nb_4(kj) = forcing(4); %nonlin term before second substep.
Nb_5(kj) = forcing(5); %nonlin term before second substep.
Nb_6(kj) = forcing(6); %nonlin term before second substep.
end
%Nb = g.*fft(real(ifft(b)).^2); %nonlin term at second substep b
c_1 = EX2_1.*a_1 + Q_1.*(2.0*Nb_1-Nv_1); %third substep
Enew = c_1;
c_2 = EX2_2.*a_2 + Q_2.*(2.0*Nb_2-Nv_2); %third substep
EHdirNew  = c_2;
c_3 = EX2_3.*a_3 + Q_3.*(2.0*Nb_3-Nv_3); %third substep
EHpolNew = c_3;
c_4 = EX2_4.*a_4 + Q_4.*(2.0*Nb_4-Nv_4); %third substep
ETnew = c_4;
c_5 = EX2_5.*a_5 + Q_5.*(2.0*Nb_5-Nv_5); %third substep
ETHnew = c_5;
c_6 = EX2_6.*a_6 + Q_6.*(2.0*Nb_6-Nv_6); %third substep for F
Fnew = c_6;


            mu= getMu(Enew,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;

            [HDIR,HPOL,HT] = getHvals(kLength,Enew,ETnew,EHdirNew,EHpolNew,ETHnew);

for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl);
          forcing = TwoD_MidpointTest(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,Enew,Fnew,ETnew,mu1,mu3,t+h,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing,t0);
Nc_1(kj) = forcing(1); %nonlin term before second substep.
Nc_2(kj) = forcing(2); %nonlin term before second substep.
Nc_3(kj) = forcing(3); %nonlin term before second substep.
Nc_4(kj) = forcing(4); %nonlin term before second substep.
Nc_5(kj) = forcing(5); %nonlin term before second substep.
Nc_6(kj) = forcing(6); %nonlin term before second substep.
end
%Nc = g.*fft(real(ifft(c)).^2); %nonlin term at third substep
v_1 = EX1_1.*v_1 + Nv_1.*f1_1 + 2.0*(Na_1+Nb_1).*f2_1 + Nc_1.*f3_1; %full step
v_2 = EX1_2.*v_2 + Nv_2.*f1_2 + 2.0*(Na_2+Nb_2).*f2_2 + Nc_2.*f3_2; %full step
v_3 = EX1_3.*v_3 + Nv_3.*f1_3 + 2.0*(Na_3+Nb_3).*f2_3 + Nc_3.*f3_3; %full step
v_4 = EX1_4.*v_4 + Nv_4.*f1_4 + 2.0*(Na_4+Nb_4).*f2_4 + Nc_4.*f3_4; %full step
v_5 = EX1_5.*v_5 + Nv_5.*f1_5 + 2.0*(Na_5+Nb_5).*f2_5 + Nc_5.*f3_5; %full step
v_6 = EX1_6.*v_6 + Nv_6.*f1_6 + 2.0*(Na_6+Nb_6).*f2_6 + Nc_6.*f3_6; %full step

E = v_1;
EHdir = v_2;
EHpol = v_3;
ET = v_4;
ETH = v_5;
F = v_6;

Re_l = KE^2.0/epzilon/nu;
if ( t/TauL0 <= t0Star + nPrint*storageInterval ) && ( (t+h)/TauL0 >= t0Star + nPrint*storageInterval )
    nPrint = nPrint + 1;
t
    tStar = t/TauL0
Froude
Re_l = KE^2.0/epzilon/nu


%u = real(ifft(v)); %pass back to physical space (this problem only)

%BuoyancyRe = Froude^2*Re_l
save('checkpoint.mat','v_1','v_2','v_3','v_4','v_5','v_6','t','tStar','counter')
counter = counter + 1;
if (mod(counter,10)==0)
StorageName = append('checkpoint',num2str(counter));
StorageName = append(StorageName,'.mat');
save(StorageName,'v_1','v_2','v_3','v_4','v_5','v_6','t','tStar','counter')
end
save('kValues.mat','kVals')
disp('Storing, Checkpoint ')

if abs(BuoyancyRe-Froude^2*Re_l)<0.00001
	
        disp('Steady State Achieved, ending loop early')
        return
else
BuoyancyRe = Froude^2*Re_l
end

end


end
elseif loadCheckpoint_Flag == 1
load('checkpoint.mat')
disp('previous checkpoint data loaded')
E = v_1;
EHdir = v_2;
EHpol = v_3;
ET = v_4;
ETH = v_5;
F = v_6;

Enew = v_1;
EHdirNew = v_2;
EHpolNew = v_3;
ETnew = v_4;
ETHnew = v_5;
Fnew = v_6;
tStar
tStarMax = deltaTstarET_Target-tStar %because upon resume, need to recalculate n.
tmax = tStarMax*TauL0;
nmax = round(tmax/h); nplt = floor((tmax/100)/h);
tRestart = t;
tStarRestart = t/TauL0;
nPrint = 1;
for n = 1:nmax
t = tRestart+n*h; %increment time

 mu= getMu(E,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;

%prepare H (preparation H)

[HDIR,HPOL,HT] = getHvals(kLength,E,ET,EHdir,EHpol,ETH);

  KE = 0.5*trapezoidalIntegration(kVals,E);
  epzilon = 2*nu*trapz(kVals,kVals.^2.*Enew);
  Froude = KE/epzilon/bf;



for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl);
          [forcing,res,percentRes] = TwoD_MidpointTest(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,E,F,ET,mu1,mu3,t,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing,t0);
          residuals(kj) = res;
          percentResiduals(kj) = percentRes;

Nv_1(kj) = forcing(1); %nonlin term before first substep.
Nv_2(kj) = forcing(2);
Nv_3(kj) = forcing(3);
Nv_4(kj) = forcing(4); %nonlin term before first substep for ET
Nv_5(kj) = forcing(5);
Nv_6(kj) = forcing(6);
end


a_1 = EX2_1.*v_1 + Q_1.*Nv_1;  %first substep solution E.
Enew = a_1;
a_2 = EX2_2.*v_2 + Q_2.*Nv_2;  %first substep solution EHdir.
EHdirNew = a_2;
a_3 = EX2_3.*v_3 + Q_3.*Nv_3;  %first substep solution EHpol.
EHpolNew = a_3;
a_4 = EX2_4.*v_4 + Q_4.*Nv_4;  %first substep solution ET.
ETnew = a_4;
a_5 = EX2_5.*v_5 + Q_5.*Nv_5;  %first substep solution ETH.
ETHnew = a_5;
a_6 = EX2_6.*v_6 + Q_6.*Nv_6;  %first substep solution F.
Fnew = a_6;



 mu= getMu(a_1,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;


[HDIR,HPOL,HT] = getHvals(kLength,Enew,ETnew,EHdirNew,EHpolNew,ETHnew);


for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl);
          forcing = TwoD_MidpointTest(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,Enew,Fnew,ETnew,mu1,mu3,t+h/2.0,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing,t0);
Na_1(kj) = forcing(1); %nonlin term before second substep.
Na_2(kj) = forcing(2); %nonlin term before second substep.
Na_3(kj) = forcing(3); %nonlin term before second substep.
Na_4(kj) = forcing(4); %nonlin term before second substep.
Na_5(kj) = forcing(5); %nonlin term before second substep.
Na_6(kj) = forcing(6); %nonlin term before second substep.
end
%Na = g.*fft(real(ifft(a)).^2); %nonlin term at first substep a
b_1 = EX2_1.*v_1 + Q_1.*Na_1; %second substep
Enew = b_1;
b_2 = EX2_2.*v_2 + Q_2.*Na_2;
EHdirNew = b_2;
b_3 = EX2_3.*v_3 + Q_3.*Na_3; %second substep
EHpolNew = b_3;
b_4 = EX2_4.*v_4 + Q_4.*Na_4; %second substep
ETnew = b_4;
b_5 = EX2_5.*v_5 + Q_5.*Na_5; %second substep
ETHnew = b_5;
b_6 = EX2_6.*v_6 + Q_6.*Na_6; %second substep
Fnew = b_6;

mu= getMu(Enew,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;

[HDIR,HPOL,HT] = getHvals(kLength,Enew,ETnew,EHdirNew,EHpolNew,ETHnew);

for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl); 
          forcing = TwoD_MidpointTest(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,Enew,Fnew,ETnew,mu1,mu3,t+h/2.0,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing,t0);
Nb_1(kj) = forcing(1); %nonlin term before second substep.
Nb_2(kj) = forcing(2); %nonlin term before second substep.
Nb_3(kj) = forcing(3); %nonlin term before second substep.
Nb_4(kj) = forcing(4); %nonlin term before second substep.
Nb_5(kj) = forcing(5); %nonlin term before second substep.
Nb_6(kj) = forcing(6); %nonlin term before second substep.
end
%Nb = g.*fft(real(ifft(b)).^2); %nonlin term at second substep b
c_1 = EX2_1.*a_1 + Q_1.*(2.0*Nb_1-Nv_1); %third substep
Enew = c_1;
c_2 = EX2_2.*a_2 + Q_2.*(2.0*Nb_2-Nv_2); %third substep
EHdirNew  = c_2;
c_3 = EX2_3.*a_3 + Q_3.*(2.0*Nb_3-Nv_3); %third substep
EHpolNew = c_3;
c_4 = EX2_4.*a_4 + Q_4.*(2.0*Nb_4-Nv_4); %third substep
ETnew = c_4;
c_5 = EX2_5.*a_5 + Q_5.*(2.0*Nb_5-Nv_5); %third substep
ETHnew = c_5;
c_6 = EX2_6.*a_6 + Q_6.*(2.0*Nb_6-Nv_6); %third substep for F
Fnew = c_6;


            mu= getMu(Enew,kVals); %mu3 of 'Spectral modelling for passive scalar dynamics in hom anis turb'
            mu1 = A1*mu;
            mu3 = A3*mu;

            [HDIR,HPOL,HT] = getHvals(kLength,Enew,ETnew,EHdirNew,EHpolNew,ETHnew);

for kj = 1:length(kVals)
            kjl = kj;
            k = kVals(kjl);
          forcing = TwoD_MidpointTest(bf,nu,D,kjl,kVals(kjl),kVals,HPOL,HDIR,HT,Enew,Fnew,ETnew,mu1,mu3,t+h,weight,du,qjMin,qjMax,ySquaredAvg,triadFlag,outsideCutCell,Q11,CxVals,CyVals,insideCutCell,ExtForcing,t0);
Nc_1(kj) = forcing(1); %nonlin term before second substep.
Nc_2(kj) = forcing(2); %nonlin term before second substep.
Nc_3(kj) = forcing(3); %nonlin term before second substep.
Nc_4(kj) = forcing(4); %nonlin term before second substep.
Nc_5(kj) = forcing(5); %nonlin term before second substep.
Nc_6(kj) = forcing(6); %nonlin term before second substep.
end
%Nc = g.*fft(real(ifft(c)).^2); %nonlin term at third substep
v_1 = EX1_1.*v_1 + Nv_1.*f1_1 + 2.0*(Na_1+Nb_1).*f2_1 + Nc_1.*f3_1; %full step
v_2 = EX1_2.*v_2 + Nv_2.*f1_2 + 2.0*(Na_2+Nb_2).*f2_2 + Nc_2.*f3_2; %full step
v_3 = EX1_3.*v_3 + Nv_3.*f1_3 + 2.0*(Na_3+Nb_3).*f2_3 + Nc_3.*f3_3; %full step
v_4 = EX1_4.*v_4 + Nv_4.*f1_4 + 2.0*(Na_4+Nb_4).*f2_4 + Nc_4.*f3_4; %full step
v_5 = EX1_5.*v_5 + Nv_5.*f1_5 + 2.0*(Na_5+Nb_5).*f2_5 + Nc_5.*f3_5; %full step
v_6 = EX1_6.*v_6 + Nv_6.*f1_6 + 2.0*(Na_6+Nb_6).*f2_6 + Nc_6.*f3_6; %full step

E = v_1;
EHdir = v_2;
EHpol = v_3;
ET = v_4;
ETH = v_5;
F = v_6;
Enew = E;


Re_l = KE^2.0/epzilon/nu;
if ( t/TauL0 <= tStarRestart+nPrint*storageInterval) && ( (t+h)/TauL0 >= tStarRestart+ nPrint*storageInterval )
    nPrint = nPrint + 1;
t
    tStar = t/TauL0
Froude
Re_l = KE^2.0/epzilon/nu


%u = real(ifft(v)); %pass back to physical space (this problem only)

%BuoyancyRe = Froude^2*Re_l
save('checkpoint.mat','v_1','v_2','v_3','v_4','v_5','v_6','t','tStar','counter')
counter = counter + 1;
if (mod(counter,10))
StorageName = append('checkpoint',num2str(counter));
StorageName = append(StorageName,'.mat');
save(StorageName,'v_1','v_2','v_3','v_4','v_5','v_6','t','tStar','counter')
end
disp('Storing, Checkpoint ')

if abs(BuoyancyRe-Froude^2*Re_l)<0.00001
        disp('Steady State Achieved, ending loop early')
        return
else
BuoyancyRe = Froude^2*Re_l
end


end


end
end %if load checkpointFlag = 1;
% Save results
save('checkpoint.mat','v_1','v_2','v_3','v_4','v_5','v_6','t','tStar','counter')
fprintf('=== Finished SLURM task %d ===\n', task_id);




