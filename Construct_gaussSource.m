function sourceFcn = Construct_gaussSource(xo, yo, peak, width)
    sourceFcn = @(x, y) peak*exp(-((x - xo).^2 + (y - yo).^2)/(2*width^2));
end