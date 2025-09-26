function [w] = update_w_from_q(p_interp,s,q,nqs,h_sohle,WA_rand)

% this function updates the water level from the discharge values for all river segments
% - inputs: water level -discharge relationships (tables), river side,total number of river sections, river floor heights in all segemnts, sampled uncertainties (epistemic) 
% - output: water level time series at all river segemnts of specified river side

w=zeros(size(q));
    for n=1:nqs
        w(:,n)=max(interp1(p_interp{n+nqs*(s-1),1}(:,1),p_interp{n+nqs*(s-1),1}(:,2),q(:,n),'linear','extrap')+WA_rand, 0);
        w(:,n)=w(:,n)+h_sohle(1,n);
    end
end

