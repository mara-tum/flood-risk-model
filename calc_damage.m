function [damage] = calc_damage(volumen,seg,vd_rel)

% this function calculates the damage (resulting from dike breaches/overtopping) for all segemnts
% input: inundation volume (for all segments), volume-damage relationship(tables), segment ids that breached in one impact zone
damage=zeros(length(seg),1);
for i=1:length(seg)
    damage(i,1)=interp1(vd_rel{1,seg(i)}(:,2),vd_rel{1,seg(i)}(:,3),volumen(i),'linear', 'extrap'); %Dir Damage Bay
end

end




