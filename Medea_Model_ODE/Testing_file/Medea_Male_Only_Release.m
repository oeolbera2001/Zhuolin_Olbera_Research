% Male only release comparison of the forward and reversal case. Make sure
% to set mu_0 = 0.1, since take over is not possible with mu_0 = 0

Pf = baseline_parameters2;
Bifurcation2;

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

%% Looking for minimum threshold with male only release in the forward case

left_int = 1;
right_int = 1000000000; 
vf_vec = 0.55:0.01:1; 
min_r_vec = NaN(size(vf_vec)); 


forward_medea = bisection_method_male_only(left_int, right_int, vf_vec, min_r_vec, E1_MFE, E2_MFE, E3_MFE,...
    F1_MFE, F2_MFE, F3_MFE, M1_MFE, M2_MFE, M3_MFE, tfinal);

T = table(vf_vec', forward_medea(end,:)', 'VariableNames', {'vf','min_release'});

%% Initial conditons for the reversal 

E1_WFE = 0;
F1_WFE = 0;
M1_WFE = 0;

vf_vec_reverseWFE = 0.55:0.01:0.9;
min_r_reverseWFE = NaN(size(vf_vec_reverseWFE));

E2_init = E2_plot(4,:);
E3_init = E3_plot(4,:);
E2_cut = E2_init(55:end - 10);
E3_cut = E3_init(55:end-10);

E2_cut(isnan(E2_cut)) = 0;
E3_cut(isnan(E3_cut)) = 0;

store_vals = cell(size(vf_vec_reverseWFE));

for i = 1:length(E2_cut)

    % Setting up different initial conditions based off of varying vf
    F2_WFE = 0.5*Pf.psi/Pf.mu_f(2)*E2_cut(i);
    F3_WFE = 0.5*Pf.psi/Pf.mu_f(3)*E3_cut(i);
    M2_WFE = 0.5*Pf.psi/Pf.mu_m(2)*E2_cut(i);
    M3_WFE = 0.5*Pf.psi/Pf.mu_m(3)*E3_cut(i);

    reverse_medea = bisection_method_male_only(left_int, right_int, vf_vec_reverseWFE, min_r_reverseWFE, E1_WFE, E2_cut(i), E3_cut(i),...
        F1_WFE, F2_WFE, F3_WFE, M1_WFE, M2_WFE, M3_WFE, tfinal);
    
    store_vals{i} = reverse_medea;

end



%% Testing

F2_WFE = 0.5*Pf.psi/Pf.mu_f(2)*E2_cut(end-3);
F3_WFE = 0.5*Pf.psi/Pf.mu_f(3)*E3_cut(end-3);
M2_WFE = 0.5*Pf.psi/Pf.mu_m(2)*E2_cut(end-3);
M3_WFE = 0.5*Pf.psi/Pf.mu_m(3)*E3_cut(end-3);

reverse_medea = bisection_method_male_only(left_int, right_int, 0.87, min_r_reverseWFE, E1_WFE, E2_cut(end-3), E3_cut(end-3),...
        F1_WFE, F2_WFE, F3_WFE, M1_WFE, M2_WFE, M3_WFE, tfinal)

%% Plotting

left_axis = store_vals{1};
right_axis = store_vals{2};

figure; 
yyaxis left 
plot(vf_vec_reverseWFE, left_axis)
ylabel('Full male')

yyaxis right 
plot(vf_vec_reverseWFE,right_axis)
ylabel('90% males')

left_axis2 = store_vals{3};
right_axis2 = store_vals{4};

figure; 
yyaxis left 
plot(vf_vec_reverseWFE, left_axis2)
ylabel('80% males')

yyaxis right 
plot(vf_vec_reverseWFE,right_axis2)
ylabel('70% males')





