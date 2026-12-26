% Testing file 

clear;
clc;

Pf = baseline_parameters2;

%% Population Reproduction number G_000

G_000 = (Pf.phi(1,1) * Pf.psi) / (2 * Pf.mu_f(1) * (Pf.mu_e(1) + Pf.psi));

%% Initial conditions at the MFE

% M for Medea population that I am introducing
M = 20;
E1_MFE = (1 - 1/G_000)*Pf.K;
E2_MFE = 0;
E3_MFE = 0;
F1_MFE = (Pf.psi*E1_MFE)/(2*Pf.mu_f(1));
F2_MFE = 0;
F3_MFE = 0;
M1_MFE = (Pf.psi*E1_MFE)/(2*Pf.mu_m(1));
M2_MFE = 0;
M3_MFE = 0;
tfinal = 7;

%%  

vf_vec = 0.55:0.01:1;
min_r = NaN(size(vf_vec));   % total mosquitoes released
min_t = NaN(size(vf_vec));   % days until wild type is eliminated
max_releases = 3000;
values = cell(size(vf_vec));

for i = 1:length(vf_vec)
    MFE = medea_function(E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE, F3_MFE, ...
                         M1_MFE, M2_MFE, M3_MFE, tfinal, vf_vec(i));
    last_week = MFE(end,:);
    counter = 0;
    t_elapsed = tfinal;       % initial no-release week counts as elapsed
    t_takeover = NaN;
    values{i} = MFE;

    while (last_week(2) > 1 || last_week(5) > 1) && counter < max_releases
        new_week = medea_function(last_week(8), last_week(9), last_week(10), ...
                                  last_week(2), last_week(3) + 0.5*M, last_week(4), ...
                                  last_week(5), last_week(6) + 0.5*M, last_week(7), ...
                                  tfinal, vf_vec(i));
        counter   = counter + M;
        values{i} = [values{i}; t_elapsed + new_week(:,1), new_week(:,2:end)];

        % first time step within this week where F1 or M1 drops to <= 1
        hit = find(new_week(:,2) <= 1 & new_week(:,5) <= 1, 1);
        if ~isempty(hit)
            t_takeover = t_elapsed + new_week(hit,1);
        end

        t_elapsed = t_elapsed + tfinal;
        last_week = new_week(end,:);
    end

    if last_week(2) <= 1 || last_week(5) <= 1
        min_r(i) = counter;
        min_t(i) = t_takeover;
    end
end

%%

figure;
yyaxis left;  plot(vf_vec, min_r, '-o'); ylabel('Total released');
yyaxis right; plot(vf_vec, min_t, '-s'); ylabel('Days to takeover');
xlabel('v_f');

%%

% pick the v_f you want to look at
i = find(abs(vf_vec - 0.8) < 1e-9);

T = values{i};           % [t, F1 F2 F3 M1 M2 M3 E1 E2 E3]
t = T(:,1);

groups = {'Eggs (E)',  8:10;
          'Females (F)', 2:4;
          'Males (M)',   5:7};
colors = lines(3);

figure;
for g = 1:3
    subplot(3,1,g); hold on;
    for k = 1:3
        plot(t, T(:, groups{g,2}(k)), 'Color', colors(k,:), 'LineWidth', 1.5, ...
             'DisplayName', sprintf('Genotype %d', k));
    end

    % dotted lines at each release
    xline(tfinal:tfinal:t(end)-tfinal, ':', 'Color', [0.7 0.7 0.7], ...
          'HandleVisibility', 'off');

    % dashed red line where F1 and M1 are both gone (successful runs only)
    if ~isnan(min_t(i))
        xline(min_t(i), '--r', 'HandleVisibility', 'off');
    end

    ylabel(groups{g,1});
    legend('Location', 'best');
    grid on;
end
xlabel('Time (days)');
sgtitle(sprintf('Population dynamics, v_f = %.2f', vf_vec(i)));