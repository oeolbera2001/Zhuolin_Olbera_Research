% Bisection method but male only release

function output = bisection_method_male_only(left_int, right_int, vf_vec, min_r_vec, E1, E2, E3, F1, F2, F3, M1, M2, M3,tfinal)

% tolerance and max iterations.
tol = 1; 
max_iteration = 100;
output = NaN(size(vf_vec)); 

    for i = 1:length(vf_vec)
        disp(vf_vec(i))
        % Choose an interval [a,b] to look for a threshold.
        a = left_int;
        b = right_int;
        iter = 0; % Keeps track of iterations in the while loop
    
        % Forward simulations using a and b as introduction values for Medea
        % mosquitoes.
        a_int = medea_function(E1, E2, E3, F1, F2, F3, M1 + a, M2, M3, tfinal, vf_vec(i));
        b_int = medea_function(E1, E2, E3, F1, F2, F3, M1 + b, M2, M3, tfinal, vf_vec(i));
        E1_a = a_int(:,9);
        E1_b = b_int(:,9);
    
        % If the a value succeeds, then there is no need to continue looking for a
        % threshold. If b fails, the same logic holds. We check the last value of
        % the wild-type eggs. If they disapperar, population replacement is
        % successful.
        if E1_a(end) < 1
            min_r_vec(i) = a;
            continue
        elseif E1_b(end) >= 1
            disp("There is no minimum population found in your interval [a,b]")
            continue
        end
    
        while (b-a) > tol && iter < max_iteration
            mid = (a + b) / 2;
            mid_int = medea_function(E1, E2, E3, F1, F2, F3, M1 + mid, M2, M3,tfinal,vf_vec(i));
            E1_mid = mid_int(:,9);
    
            if E1_mid(end) < 1
                b = mid;   % mid succeeded, so threshold is in [a, mid]
            else
                a = mid;   % mid failed, so threshold is in [mid, b]
            end
    
            iter = iter + 1;
            
        end
    
        min_r_vec(i) = floor(b); % Choose ceiling of b at the end of while loop
        output(i) = min_r_vec(i);
    end
end