% Function: signed volume enclosed by a triangle mesh.

function V = signed_volume(v,f)
    V = sum(dot(v(f(:,1),:),cross(v(f(:,2),:),v(f(:,3),:),2),2))/6;
end
