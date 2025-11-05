conda create -n proteinmpnn-r python=3.10
conda activate proteinmpnn-r
python -m pip install --upgrade pip
python -m pip install torch torchvision torchaudio numpy
#验证 PyTorch 与 Metal 加速（MPS）可用性：
python -c "import torch; print('torch', torch.__version__); print('mps available:', torch.backends.mps.is_available())"
#torch 2.9.0
#mps available: True
#确认当前 python 路径（用于 R 封装 python_bin ）：
python -c "import sys; print(sys.executable)"
#/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python
#- 测试 ProteinMPNN 主脚本是否可用：
python ProteinMPNN/protein_mpnn_run.py --help

#运行一个最小示例（输出到 outputs/r_outputs ）：
python ProteinMPNN/protein_mpnn_run.py --pdb_path /Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_monomers/pdbs/6MRR.pdb --out_folder /Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/r_outputs --num_seq_per_target 2 --sampling_temp "0.1 0.2" --suppress_print 1