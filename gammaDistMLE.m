function [alpha,beta,invalid] = gammaDistMLE(x,w,epsilon,maxIter)
%Maximum likelihood estimation of gamma distribution; it adopts an
%iterative process as there is no closed-form solution, see
%https://ieeexplore.ieee.org/abstract/document/6290567 for details

if nargin == 2
    epsilon = 0.01;
    maxIter = 5;
end

idx = w > 0 & x > 0;
w = w(idx);
x = x(idx);
invalid = false;

if length(w) <= 1
    alpha = 5;
    beta = 0.5;
    invalid = true;
else
    x_bar = x'*w/sum(w);
    if x_bar < 0.01
        alpha = 5;
        beta = 0.5;
        invalid = true;
    else
        log_x_bar = log(x_bar);
        x_log_bar = log(x')*w/sum(w);

        alpha_hat = 0.5/(log_x_bar-x_log_bar);

        for i = 1:maxIter
            alpha_new = 1/(1/alpha_hat+(x_log_bar-log_x_bar+log(alpha_hat)-psi(0,alpha_hat))/(alpha_hat^2*(1/alpha_hat-psi(1,alpha_hat))));
            if abs(alpha_new-alpha_hat) < epsilon
                break;
            else
                alpha_hat = alpha_new;
            end
        end
    
        alpha = alpha_new;
        beta = alpha/x_bar;
    end
end

end