nohup /usr/bin/time -v matlab -nodisplay -batch "VaryingWorkersVaryingSubdomains(false)" > benchmark_overnight.log 2>&1 < /dev/null &

nohup bash -c '
/usr/bin/time -v matlab -nodisplay -batch "Lap2DTDriver"
/usr/bin/time -v matlab -nodisplay -batch "Lap2DGeometryDriver"
' > mesh_geometry_overnight.log 2>&1 < /dev/null &

nohup bash -c '
/usr/bin/time -v matlab -nodisplay -batch "Lap2DTOverlapDriver"
/usr/bin/time -v matlab -nodisplay -batch "Lap2DFixedWorkersScalingSubdomains"
' > overlap_scalability_overnight.log 2>&1 < /dev/null &