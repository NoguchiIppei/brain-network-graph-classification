#!/bin/zsh

## 以下の関数の定義をインポートします
#   divide_conf
#   set_cpu_num
#   set_seed
#   set_dir
#   set_def_param
#   show_param
#   get_name
#   get_tpl_name
#   get_exp_name
#   get_sname
#   get_tpl_sname
#   get_exp_sname
#   make_all_graph
#   make_graph_for_fig
#   make_graph
#   make_all_result
#   make_result_for_fig
#   make_result
#   make_all_figure
#   get_res_name
#   make_scat_figure
#   make_merge_figure
#   make_figure
#   make_figure_header_opt
#   make_figure_header
#   is_normalized
#   make_figure_body
#   print_met_list_allseed
#   print_met_list
#   make_pdf
#   clean
#   test_exp
#   make_org
#   print_org_fig
#   print_org_scat_fig
#   print_org_merge_fig
. ~/bin/nstools/makeit/makeit_core.sh

## グラフの自動生成で使用する関数 (make_graph_HU) の定義
# NOTE: この関数では以下の変数が使用できます
#    $th : Threshold of adjacency
#    $dis : Kind of disease
# NOTE: 出力の各行では，以下を空白区切りに書かれるようにしてください
#    1 列目： ノード i の番号(0 以上の整数)
#    2 列目： ノード j の番号(0 以上の整数)
#    3 列目： リンク (i, j) の重み(0 以上の実数)
# NOTE: gen_graph を使う場合は，gen_graph の出力をそのまま標準出力させればいいです

## グラフ HU のリンクリストを標準出力するように以下の関数を完成させてください
function make_graph_HU () {

    local s=$1        # シード番号
    local tpl_dir=$2  # トポロジファイルの保存ディレクトリ
    local tpl_name=$3 # トポロジファイルのベースネーム

    ## --- begin ---
    disease=$(cat $(ls data/*.txt | awk "NR==$s") | grep "dis:" | awk '{print $2}')
    
    cat `ls data/*.txt | awk "NR==$s"` | grep -v "^dis:" > tmp2_$$-$s.tpl
    python reduce_graph.py tmp2_$$-$s.tpl $th  >  s-${s}_n-40_n_neighbors-${n_neighbors}.tpl

    if [ "$dis" != "all" ] && [ "$dis" != "$disease" ]; then
       echo "none"
    else
	echo "dis: $disease"           # 病名出力
	cat s-${s}_n-40_n_neighbors-${n_neighbors}.tpl  # トポロジを出力
	
	if [ `cat s-${s}_n-40_n_neighbors-${n_neighbors}.tpl | head -n 1 | awk '{print $1}'` = 'none' ] ; then
            echo ""   # mtype や sex が該当しない場合は空行を出力
	else
            # graph_stats を使って，正規化ラプラシアン行列 N の固有値と固有ベクトルをに出力
            cat s-${s}_n-40_n_neighbors-${n_neighbors}.tpl | graph_stats -e N -v N -s tmp_$$-$s.dat
            cat eig_N-tmp_$$-$s.dat | awk '{print "EIG: " $0}'
            cat eigvec_N-tmp_$$-$s.dat | awk '{print "EIGVEC: " $0}'

            /bin/rm eig_N-tmp_$$-$s.dat
            /bin/rm eigvec_N-tmp_$$-$s.dat
	fi	
    fi
    ## --- end -----
}


## 実験 NO_SHIFT を実行し，実験結果を標準出力する関数(make_result_NO_SHIFT) の定義
# NOTE: この関数内では以下の変数が使用できます
#    $th : Threshold of adjacency
#    $dis : Kind of disease
#    $r : Rank r
#    $sigma_theta : Parameter of norm, p
#    $sigma_alpha : Parameter of norm, p
#    $n_neighbors : Number of bins
# 実験 NO_SHIFT の結果を標準出力するように以下の関数を完成させてください
function make_result_NO_SHIFT () {
    
    local s=$1        # シード番号
    local tpl_file=$2 # トポロジファイル
    local tpl_dir=`dirname $tpl_file` # トポロジファイルの保存ディレクトリ
    local log_dir=$3  # ログファイルの保存ディレクトリ
    local tpl_name=`basename $tpl_file .tpl` # トポロジファイルのベースネーム
    local log_name=$4 # ログファイルのベースネーム
    mkdir -p ".NPY"
    mkdir -p ".NPY/NO_SHIFT/"

    # --- begin ---
    # cat "tpl/HU/s-${s}_n-40_n_neighbors-${n_neighbors}.tpl" | grep "EIG:"  | awk '{print $2 " " $3}' > eig-tmp_$$-$s.dat
    # cat "tpl/HU/s-${s}_n-40_n_neighbors-${n_neighbors}.tpl" | grep "EIGVEC:" | awk '{print $2 " " $3 " " $4}' > eigvec-tmp_$$-$s.dat
    # cat $tpl_file | grep ""

    cat $tpl_file | grep "EIG:"  | awk '{print $2 " " $3}' > eig_N-tmp_$$-$s.dat
    cat $tpl_file | grep "EIGVEC:" | awk '{print $2 " " $3 " " $4}' > eigvec_N-tmp_$$-$s.dat

    # シフト量は適宜変更
    # python shift_vec.py eig-tmp_$$-$s.dat eigvec-tmp_$$-$s.dat $r 0 | python convert_to_subspace.py "orig-tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"
    python shift_vec.py eig_N-tmp_$$-$s.dat eigvec_N-tmp_$$-$s.dat $r 0 | python convert_to_subspace.py "tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"


    mv  "tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy" .NPY/NO_SHIFT/

    # echo "NPY_ORIG: .NPY/NO_SHIFT/orig-tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"
    echo "NPY_TMP:  .NPY/NO_SHIFT/tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"

    # /bin/rm eig-tmp_$$-$s.dat
    # /bin/rm eigvec-tmp_$$-$s.dat
    /bin/rm eig_N-tmp_$$-$s.dat
    /bin/rm eigvec_N-tmp_$$-$s.dat

    # --- end ---
}

## 実験 AVERAGE_SHIFT を実行し，実験結果を標準出力する関数(make_result_AVERAGE_SHIFT) の定義
# NOTE: この関数内では以下の変数が使用できます
#    $th : Threshold of adjacency
#    $dis : Kind of disease
#    $r : Rank r
#    $sigma_theta : Parameter of norm, p
#    $sigma_alpha : Parameter of norm, p
#    $n_neighbors : Number of bins
# 実験 AVERAGE_SHIFT の結果を標準出力するように以下の関数を完成させてください
function make_result_AVERAGE_SHIFT () {
    
    local s=$1        # シード番号
    local tpl_file=$2 # トポロジファイル
    local tpl_dir=`dirname $tpl_file` # トポロジファイルの保存ディレクトリ
    local log_dir=$3  # ログファイルの保存ディレクトリ
    local tpl_name=`basename $tpl_file .tpl` # トポロジファイルのベースネーム
    local log_name=$4 # ログファイルのベースネーム
    mkdir -p ".NPY/AVERAGE_SHIFT"

    # --- begin ---
    # cat "tpl/HU/s-${s}_n-40_n_neighbors-${n_neighbors}.tpl" | grep "EIG:"  | awk '{print $2 " " $3}' > eig-tmp_$$-$s.dat
    # cat "tpl/HU/s-${s}_n-40_n_neighbors-${n_neighbors}.tpl" | grep "EIGVEC:" | awk '{print $2 " " $3 " " $4}' > eigvec-tmp_$$-$s.dat

    cat $tpl_file | grep "EIG:"  | awk '{print $2 " " $3}' > eig_N-tmp_$$-$s.dat
    cat $tpl_file | grep "EIGVEC:" | awk '{print $2 " " $3 " " $4}' > eigvec_N-tmp_$$-$s.dat

    mkdir -p ".NPY/AVERAGE_SHIFT"

    # シフト量は適宜変更
    # python shift_vec.py eig-tmp_$$-$s.dat eigvec-tmp_$$-$s.dat $r 1 | python convert_to_subspace.py "orig-tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"
    python shift_vec.py eig_N-tmp_$$-$s.dat eigvec_N-tmp_$$-$s.dat $r 1 | python convert_to_subspace.py "tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"

    mv "tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy" .NPY/AVERAGE_SHIFT/

    # echo "NPY_ORIG: .NPY/AVERAGE_SHIFT/orig-tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"
    echo "NPY_TMP:  .NPY/AVERAGE_SHIFT/tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"

    # /bin/rm eig-tmp_$$-$s.dat
    # /bin/rm eigvec-tmp_$$-$s.dat
    /bin/rm eig_N-tmp_$$-$s.dat
    /bin/rm eigvec_N-tmp_$$-$s.dat
    # --- end ---    # your task
    # --- end ---
}

## 実験 OPT_SHIFT を実行し，実験結果を標準出力する関数(make_result_OPT_SHIFT) の定義
# NOTE: この関数内では以下の変数が使用できます
#    $th : Threshold of adjacency
#    $dis : Kind of disease
#    $r : Rank r
#    $sigma_theta : Parameter of norm, p
#    $sigma_alpha : Parameter of norm, p
#    $n_neighbors : Number of bins
# 実験 OPT_SHIFT の結果を標準出力するように以下の関数を完成させてください
function make_result_OPT_SHIFT () {
    
    local s=$1        # シード番号
    local tpl_file=$2 # トポロジファイル
    local tpl_dir=`dirname $tpl_file` # トポロジファイルの保存ディレクトリ
    local log_dir=$3  # ログファイルの保存ディレクトリ
    local tpl_name=`basename $tpl_file .tpl` # トポロジファイルのベースネーム
    local log_name=$4 # ログファイルのベースネーム
    
    # ノード数はファイル名の規則(n-1000)から1000と仮定
    # 必要であれば引数化してください
    local n=40

    mkdir -p ".NPY"
    mkdir -p ".NPY/OPT_SHIFT/"

    # --- begin ---
    # cat "tpl/HU/s-${s}_n-40_n_neighbors-${n_neighbors}.tpl" | grep "EIG:"  | awk '{print $2 " " $3}' > eig-tmp_$$-$s.dat
    # cat "tpl/HU/s-${s}_n-40_n_neighbors-${n_neighbors}.tpl" | grep "EIGVEC:" | awk '{print $2 " " $3 " " $4}' > eigvec-tmp_$$-$s.dat


    cat $tpl_file | grep "EIG:"  | awk '{print $2 " " $3}' > eig_N-tmp_$$-$s.dat
    cat $tpl_file | grep "EIGVEC:" | awk '{print $2 " " $3 " " $4}' > eigvec_N-tmp_$$-$s.dat

    # find_opt_c.sh [ノード数] [ランク] [固有値ファイル]
    
    local opt_c_orig=`./find_opt_c.sh $n $r "eig-tmp_$$-$s.dat" 2> /dev/null`
    local opt_c_target=`./find_opt_c.sh $n $r "eig_N-tmp_$$-$s.dat" 2> /dev/null`

    # 値が取れなかった場合は 0 とする
    if [ -z "$opt_c_orig" ]; then opt_c_orig=0; fi
    if [ -z "$opt_c_target" ]; then opt_c_target=0; fi

    # 第4引数を 0 から 計算した変数 に変更
    
    # python shift_vec.py eig-tmp_$$-$s.dat eigvec-tmp_$$-$s.dat $r $opt_c_orig | python convert_to_subspace.py "orig-tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"
    python shift_vec.py eig_N-tmp_$$-$s.dat eigvec_N-tmp_$$-$s.dat $r $opt_c_target | python convert_to_subspace.py "tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy"

    mv "tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy" .NPY/OPT_SHIFT/

    # echo "NPY_ORIG: .NPY/OPT_SHIFT/orig-tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy (c=$opt_c_orig)"
    echo "NPY_TMP:  .NPY/OPT_SHIFT/tmp-n_neighbors-${n_neighbors}_r-${r}_s-${s}.npy (c=$opt_c_target)"

    # /bin/rm eig-tmp_$$-$s.dat
    # /bin/rm eigvec-tmp_$$-$s.dat
    /bin/rm eig_N-tmp_$$-$s.dat
    /bin/rm eigvec_N-tmp_$$-$s.dat
    # --- end ---
}



## 図にする実験結果を標準出力する関数(get_*) の定義
#   例えば，$all_log_file の 5 列目に count がある場合:
#         cat $all_log_file | awk '{print $5}' | stats -t avg
#   例えば，$all_log_file の 5 列目に count と，6 列目に count の信頼区間がある場合:
#         cat $all_log_file | awk '{print $5 " " $6}' | stats -t avg,conf95
#   例えば，$all_log_file の単に 3 列目 と 5 列目を表示させたい場合(param = seed):
#         cat $all_log_file | awk '{print $3 " " $5}'
## 実験ログファイル($all_log_file) から計測値 score_AC の統計量を標準出力するように関数を完成させてください
function get_score_AC () {

    local all_log_file=$1  # 全てのシード番号に対する実験のログファイルを結合したファイルの名前
    
    ## --- begin ---
    # cat $all_log_file | grep "NPY_ORIG:" | awk '{print $2}' > tmp.txt
    cat $all_log_file | grep "NPY_TMP:" | awk '{print $2}' >> tmp.txt

    cat tmp.txt | sort -V| python make_W_main2.py $n_neighbors $PCA $sigma_alpha $sigma_theta | python spectral_eval.py - 2 "true_gender.txt" | grep "Accuracy" | awk '{print $3}'

    /bin/rm tmp.txt   # your task
    ## --- end -----
}

function usage_exit () {
    local prog=$1
    
    echo "USAGE: $prog [all/tpl/res/fig/org]" 1>&2
    exit 1
}

## default configure
conf_file="exam_HU.conf"   # configuration file
force_opt=0             # force option (on: 1 off: 0)
                               #   if $force_opt = 1, new files are made
                               # regardless of whether old files exist or not
make_type="all"

tpl_dir="tpl"
res_dir="res"
fig_dir="fig"
org_dir="org"
bak_dir="bak"
## ------------------

## analyze options
while getopts c:fh OPT
do
    case $OPT in
        c) conf_file=$OPTARG
            ;;
        f) force_opt=1
            ;;
        h) usage_exit $(basename $0)
            ;;
        ?) usage_exit $(basename $0)
            ;;
    esac
done
shift $((OPTIND - 1))
## ------------------

## change configure
if [ ! $1 = "" ] ; then
    make_type=$1
fi

divide_conf
set_cpu_num
set_seed
set_dir
case "$make_type" in
    "all")
        make_all_graph
        make_all_result
        make_all_figure
        make_org
        ;;
    "graph" | "tpl" ) make_all_graph ;;
    "result" | "res" ) make_all_result ;;
    "figure" | "fig" ) make_all_figure ;;
    "clean" ) clean "$@" ;;
    "org" ) make_org ;;
    "test" ) test_exp 1 ;;
esac

rm .*.$conf_file
