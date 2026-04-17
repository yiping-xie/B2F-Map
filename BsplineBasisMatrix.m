function M = BsplineBasisMatrix(k)
% function to generate the basis function matrix for uniform B-spline with
% degree k, see paper
% https://ieeexplore.ieee.org/stamp/stamp.jsp?tp=&arnumber=731996 for
% details

M = zeros(k);
for s = 0:k-1
    for n = 0:k-1
        for l = s:k-1
            M(s+1,n+1) = M(s+1,n+1) + (-1)^(l-s)*nchoosek(k,l-s)*(k-1-l)^(k-1-n);
        end
        M(s+1,n+1) = M(s+1,n+1)*nchoosek(k-1,n)/factorial(k-1);
    end
end

end

