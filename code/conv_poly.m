function [g1, g2] = conv_poly()
%CONV_POLY  Industry-standard rate-1/2, constraint length 7 code with
%octal generators (133, 171), d_free = 10 (used in IEEE 802.11a/g,
%DVB, CCSDS). Taps are listed for delays 0..6.
g1 = [1 0 1 1 0 1 1];     % 133 octal
g2 = [1 1 1 1 0 0 1];     % 171 octal
end
