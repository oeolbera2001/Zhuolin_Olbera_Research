% This file does the same thing as the bisection_method.m file, with the
% only change being that instead of an even split of the introduction
% population between females in males, we now look at the different
% possible ratios. In order for the case of 0 females to take over the
% wild-type population, mu_0 in baseline_parameters2.m needs to be set above zero, otherwise
% population replacement is not possible. I used mu_0 = 0.1

function output = bisection_method_ratio(fem_ratio, male_ratio, left_int, right_int, vf_vec, min_r_vec, E1, E2, E3, F1, F2, F3, M1, M2, M3, tfinal)

% tolerance and max iterations.
tol = 1;
max_iteration = 1000;
vf_store = NaN(size(vf_vec));

    for i = 1:length(vf_vec)
        disp(vf_vec(i))
        vf_store(i) = vf_vec(i);     

        % Choose an interval [a,b] to look for a threshold.
        a = left_int;
        b = right_int;
        iter = 0; % Keeps track of iterations in the while loop

        % Forward simulations using a and b as introduction values for Medea
        % mosquitoes.
        a_int = medea_function(E1, E2, E3, F1, F2 + fem_ratio*a, F3, M1, M2 + male_ratio*a, M3, tfinal, vf_vec(i));
        b_int = medea_function(E1, E2, E3, F1, F2 + fem_ratio*b, F3, M1, M2 + male_ratio*b, M3, tfinal, vf_vec(i));
        E1_a = a_int(:,8);
        E1_b = b_int(:,8);

        if E1_a(end) < 1
            min_r_vec(i) = a;
            continue
        elseif E1_b(end) >= 1
            disp("There is no minimum population found in your interval [a,b]")
            min_r_vec(i) = NaN;      
            continue
        end

        while (b-a) > tol && iter < max_iteration
            mid = (a + b) / 2;
            mid_int = medea_function(E1, E2, E3, F1, F2 + fem_ratio*mid, F3, M1, M2 + male_ratio*mid, M3, tfinal, vf_vec(i));
            E1_mid = mid_int(:,8);

            if E1_mid(end) < 1
                b = mid;
            else
                a = mid;
            end

            iter = iter + 1;
        end

        min_r_vec(i) = floor(b);

    end

    output = [vf_store; min_r_vec];   

end