#!/bin/zsh

. ~/bin/nstools/opt/opt.sh

error_func () {

    local c=$1

    local error=`./calc_error.py $n $N $eig_file $c`
    echo $error
}

n=$1
N=$2
eig_file=$3

min_c=0.0
max_c=2.0

eps=0.00001
max_cnt=100

# usage ::
#  func_opt $xmin $xmax [$eps] [$max_cnt] [$func]
#      find the optimal value of $func between [$xmin, $xmax]
#      (s.t., the calculational error = $eps and the upper limit of iteration count = $max_cnt)
#      (default value: eps = 0.001, max_cnt=100, func="func")
find_opt $min_c $max_c $eps $max_cnt "error_func" 
