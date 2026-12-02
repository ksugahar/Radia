function statistics = ihTemperatureStatistics(config, temperature)
%IHTEMPERATURESTATISTICS Sampled extrema and integrated mean.
evaluate = radia.simulink.ihTemperatureEvaluator(config);
statistics = evaluate(temperature);
end
