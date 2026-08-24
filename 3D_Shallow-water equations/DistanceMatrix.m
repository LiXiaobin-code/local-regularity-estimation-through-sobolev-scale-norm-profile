function DM = DistanceMatrix(dsites,ctrs)
  [M,s1] = size(dsites); [N,s2] = size(ctrs);
  if s1 ~= s2
        error('Point dimensions do not match.');
  end
  DM = zeros(M,N);
  for d=1:s1
     [dr,cc] = ndgrid(dsites(:,d),ctrs(:,d));
     DM = DM + (dr-cc).^2;
  end
  DM = sqrt(DM);
end
