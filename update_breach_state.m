function [state_breach] = update_breach_state(state_breach)

% this function updates the breach state temporarly, such that breached
% segemnts stay breached

    [t,~]=size(state_breach);
    [r,c]=find(state_breach);
    
    for i=1:length(c)
        state_breach(r(i,1):t,c(i,1))=1;
    end
end

