% This file will look at the different sex-ratios introduced in the wild-type
% population. 

% Bisection Method Implementation for finding Min_pop

% clear;
% clc;

Pf = baseline_parameters2;

%% Population Reproduction number G_000

G_000 = (Pf.phi(1,1) * Pf.psi) / (2 * Pf.mu_f(1) * (Pf.mu_e(1) + Pf.psi));

%% Initial conditions at the MFE

E1_MFE = (1 - 1/G_000)*Pf.K;
E2_MFE = 0;
E3_MFE = 0;
F1_MFE = (Pf.psi*E1_MFE)/(2*Pf.mu_f(1));
F2_MFE = 0;
F3_MFE = 0;
M1_MFE = (Pf.psi*E1_MFE)/(2*Pf.mu_m(1));
M2_MFE = 0;
M3_MFE = 0;
tfinal = 5000;

%% Loop through different sex ratios

ratio = 1;
fem_ratio = 1 - ratio; 
male_ratio = ratio; 
vf_vec = 0.55:0.01:1;
min_r_vec = NaN(size(vf_vec));
left_int = 1;
right_int = 1000000000000;
results = cell(1,10); % Array that stores each iteration of the while loop below

for i = 1:10
    % Set ratio for male and females
    fem_ratio = 1 - ratio; 
    male_ratio = ratio;

    % Run bisection method for set ratio in current iteration 
    store = bisection_method_ratio(fem_ratio, male_ratio, left_int, right_int, vf_vec, min_r_vec,...
        E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE, F3_MFE, M1_MFE, M2_MFE, M3_MFE,tfinal);

    results{i} = store;

    ratio = ratio - 0.1;

    if ratio == 0
        break
    end
    
end

%% Testing 

store = bisection_method_ratio(0.1, 0.9, left_int, right_int, vf_vec, min_r_vec,...
        E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE, F3_MFE, M1_MFE, M2_MFE, M3_MFE,tfinal);

