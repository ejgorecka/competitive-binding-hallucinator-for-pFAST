# Patch LigandMPNN for NumPy >= 1.24 compatibility (this code was generated with GPT-6.2)
cd ~/LigandMPNN

sed -i 's/\bnp\.int\b/int/g' openfold/np/residue_constants.py
sed -i 's/\bnp\.bool\b/bool/g' openfold/np/relax/utils.py
sed -i 's/\bnp\.object\b/object/g' openfold/data/templates.py
sed -i 's/return data\[ranges\]/return data[tuple(ranges)]/g' openfold/utils/tensor_utils.py

# Check for remaining deprecated NumPy aliases
grep -rnE '\bnp\.(int|float|bool|complex|object|str)\b' \
    --include="*.py" . || true

# Save compatibility patch
git diff > ../ligandmpnn_compatibility.patch

cd ..