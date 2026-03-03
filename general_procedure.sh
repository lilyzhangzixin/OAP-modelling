rm -r data/
./produce_points_for_scan_3D 
git update-index --skip-worktree analyze_fields.ipynb
python matrix_gen.py

./lorentz_transform_position Inverse

mpirun -n 10 ./calculate_fields_3D
sh combine_files.sh

python lorentz_transform_EMField.py Forward

echo "All steps completed!"
echo "Todo: messy transformed field, need to be sorted out"