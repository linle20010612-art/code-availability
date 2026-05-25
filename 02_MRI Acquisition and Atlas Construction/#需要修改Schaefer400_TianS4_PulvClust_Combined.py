cd /data/home/linle/ADHD_SC/5_ROI/

cat << 'EOF' > finalize_clustered_atlas.py
import nibabel as nib
import numpy as np
import os
from nilearn.image import resample_to_img

# Path Definitions
ref_dir = "/data/home/linle/ADHD_SC/5_ROI/0_reference/"
temp_dir = os.path.join(ref_dir, "template/")
out_dir = "/data/home/linle/ADHD_SC/5_ROI/0_reference/"

schaefer_path = os.path.join(temp_dir, "Schaefer2018_400Parcels_7Networks_order_FSLMNI152_1mm.nii")
tian_path = os.path.join(temp_dir, "Tian_Subcortex_S4_3T_2009cAsym.nii")

# PUL Cluster lists
pul_l_clusters = [os.path.join(ref_dir, f"PUL_l_MNI_Cluster{i}.nii") for i in range(1, 6)]
pul_r_clusters = [os.path.join(ref_dir, f"PUL_r_MNI_Cluster{i}.nii") for i in range(1, 6)]

def merge_atlas():
    # 1. Load Base (Schaefer 1mm)
    sch_img = nib.load(schaefer_path)
    final_data = sch_img.get_fdata().astype(np.int32)
    affine = sch_img.affine
    header = sch_img.header

    # 2. Add Tian (Shifted by 400, only in empty space)
    print("Processing Tian Atlas...")
    tian_img = resample_to_img(nib.load(tian_path), sch_img, interpolation='nearest')
    tian_data = tian_img.get_fdata().astype(np.int32)
    tian_mask = (tian_data > 0)
    tian_shifted = np.where(tian_mask, tian_data + 400, 0)
    
    # Fill empty voxels in Schaefer with Tian
    final_data = np.where((final_data == 0) & (tian_shifted > 0), tian_shifted, final_data)

    # 3. Add PUL Clusters (High Priority - Overwrites Schaefer and Tian)
    # L: 455-459 | R: 460-464
    print("Processing PUL Clusters...")
    
    # Left PUL Clusters
    for i, path in enumerate(pul_l_clusters):
        label = 455 + i
        cluster_img = resample_to_img(nib.load(path), sch_img, interpolation='nearest')
        mask = cluster_img.get_fdata() > 0.5
        final_data[mask] = label
        print(f"Added L-Cluster {i+1} as Label {label}")

    # Right PUL Clusters
    for i, path in enumerate(pul_r_clusters):
        label = 460 + i
        cluster_img = resample_to_img(nib.load(path), sch_img, interpolation='nearest')
        mask = cluster_img.get_fdata() > 0.5
        final_data[mask] = label
        print(f"Added R-Cluster {i+1} as Label {label}")

    # 4. Save Final Atlas
    output_path = os.path.join(out_dir, "Schaefer400_TianS4_PulvClust_Combined.nii.gz")
    new_img = nib.Nifti1Image(final_data, affine, header)
    nib.save(new_img, output_path)
    print(f"\n[SUCCESS] Clustered atlas saved to: {output_path}")

if __name__ == "__main__":
    merge_atlas()
EOF

# 使用 Singularity 运行
singularity exec -B /data/home/linle:/data/home/linle \
    /data/home/linle/1_software/xcp_d/xcp_d_latest.sif \
    python3 finalize_clustered_atlas.py