function radia_fld_sfun(block)
%RADIA_FLD_SFUN Compute a fixed field map once per simulation.
block.NumDialogPrms = 4;
block.DialogPrmsTunable = repmat({'Nontunable'},1,4);
points = block.DialogPrm(2).Data;
validateattributes(points,{'double'},{'2d','ncols',3,'nonempty','real','finite'});
block.NumInputPorts = 0;
block.NumOutputPorts = 2;
block.OutputPort(1).Dimensions = [size(points,1),3];
block.OutputPort(2).Dimensions = 1;
for i = 1:2
    block.OutputPort(i).DatatypeID = 0;
    block.OutputPort(i).Complexity = 'Real';
end
block.SampleTimes = [block.DialogPrm(4).Data,0];
block.SimStateCompliance = 'DisallowSimState';
block.RegBlockMethod('PostPropagationSetup',@initialize);
block.RegBlockMethod('Start',@start);
block.RegBlockMethod('Outputs',@outputs);
end

function initialize(block)
block.NumDworks = 2;
block.Dwork(1).Name = 'field';
block.Dwork(1).Dimensions = numel(block.DialogPrm(2).Data);
block.Dwork(2).Name = 'farPairs';
block.Dwork(2).Dimensions = 1;
for i = 1:2
    block.Dwork(i).DatatypeID = 0;
    block.Dwork(i).Complexity = 'Real';
    block.Dwork(i).UsedAsDiscState = true;
end
end

function start(block)
boxes = block.DialogPrm(1).Data;
points = block.DialogPrm(2).Data;
backend = string(block.DialogPrm(3).Data);
if backend == "cpu"
    [field,info] = radia.cuboidField(boxes,points);
else
    [field,info] = radia.gpu.cuboidField(boxes,"b",points,Backend=backend);
end
block.Dwork(1).Data = field(:);
block.Dwork(2).Data = info.far_pairs;
end

function outputs(block)
block.OutputPort(1).Data = reshape(block.Dwork(1).Data,[],3);
block.OutputPort(2).Data = block.Dwork(2).Data;
end
