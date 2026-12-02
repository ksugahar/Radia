function objects = ObjCntStuf(container)
%OBJCNTSTUF Return the object handles in a Radia container.

% Release each returned borrowed token with UtiDel when finished.
objects = radia.internal.callMex('radia.ObjCntStuf', container);
end
