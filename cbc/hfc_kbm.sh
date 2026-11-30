#!/bin/bash
#here-document
cat > t.sh << 'endmsg'
#!/bin/bash
#SBATCH -J ITG
#SBATCH -p hfacnormal01
#SBATCH -t 20:29:00
#SBATCH -N 2
#SBATCH -n 256
#SBATCH -o slurm%j.loop
#SBATCH -e error%j.loop
#SBATCH --comment=yjtest
echo "SLURM_JOB_NODELIST=${SLURM_JOB_NODELIST}"
echo "SLURM_NODELIST=${SLURM_NODELIST}"
date
mpirun -n 256 ./TEK
date
endmsg
make clean
make on_hfc
if [[ $? -ne 0 ]]; then
    echo "*****error in compiling****"
    exit
fi

name=kbm
for i in  0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.8 2.0 2.2 2.4 2.6
do
  dir=${name}_${i}
  rsync -avz --delete ./ ../${dir}
  cd ../${dir}
  sed "/density_unit = xxx/c\density_unit = ${i}, ${i}" cbc/input_kbm.nmlt > input.nmlt
  sbatch -J ${dir} t.sh
  cd -
done
