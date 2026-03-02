./produce_points_for_scan_3D 
git update-index --skip-worktree analyze_fields.ipynb
python matrix_gen.py
./lorentz_transform_position Forward
mpirun -n 10 ./calculate_fields_3D
sh combine_files.sh
echo "All steps completed successfully!"