function [w_breach] = calc_breach_res2(hk,p_breach)

% this function randomly samples a dike resistances for all segemnts based on the developed fragility function (pre-processing)
% Input: dike crest height, fragility function 
% output: breach resistance

p_w=rand(1,size(hk,1));
w_breach=zeros(1,length(hk));

for qs=1:length(hk)
    w_breach(1,qs)=interp1(p_breach(:,2),p_breach(:,1),p_w(1,qs));
    w_breach(1,qs)=w_breach(1,qs)+hk(qs,1);
end

