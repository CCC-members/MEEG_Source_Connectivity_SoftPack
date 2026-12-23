function y = trascendent_term(x)
% TRASCENDENT_TERM Evaluate 1 / (sqrt(pi * x) * erfcx(sqrt(x))).
%   Uses MATLAB's scaled complementary error function erfcx to avoid
%   exp(-x)/erfc(sqrt(x)) underflow and the step discontinuity around x = 731.

y     = nan(size(x));
valid = ~isnan(x);
pos   = valid & (x > 0);
large = pos & (x >= 1e12);
mid   = pos & ~large;

if any(mid(:))
    xm     = x(mid);
    y(mid) = 1 ./ (sqrt(pi .* xm) .* erfcx(sqrt(xm)));
end
if any(large(:))
    xl       = x(large);
    y(large) = 1 + 0.5 ./ xl;
end
if any(valid(:) & ~pos(:))
    y(valid & ~pos) = Inf;
end
end
