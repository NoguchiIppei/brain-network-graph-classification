# #!/usr/bin/env python
# # -*- coding: utf-8 -*-

# import sys
# import networkx as nx

# def load_graph(file_path):
#     """
#     トポロジファイルを読み込んでグラフを作成する関数。
#     数値以外が含まれる行（ヘッダー等）はスキップする
#     """
#     G = nx.Graph()
    
#     try:
#         with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
#             for line in f:
#                 # 空行やコメント行はスキップ
#                 line = line.strip()
#                 if not line or line.startswith('#'):
#                     continue
                
#                 # 空白またはタブなどで分割
#                 parts = line.split()
                
#                 # 3つ以上の要素（node1, node2, weight）がない行はスキップ
#                 if len(parts) < 3:
#                     continue
                
#                 try:
#                     u = int(float(parts[0]))
#                     v = int(float(parts[1]))
#                     w = float(parts[2])
                    
#                     G.add_edge(u, v, weight=w)
#                 except ValueError:
#                     # 数値に変換できない行（'dis:'などのヘッダー）は無視して次へ
#                     continue
                    
#     except FileNotFoundError:
#         print(f"Error: File '{file_path}' not found.", file=sys.stderr)
#         sys.exit(1)

#     return G

# def find_threshold_for_two_components(graph):
#     """
#     コンポーネント数が2になる手前の閾値を見つける関数。
#     """
#     # 重みの小さい順にソート
#     sorted_edges = sorted(graph.edges(data=True), key=lambda x: x[2]['weight'])
    
#     threshold = 0.0
#     for i, (u, v, data) in enumerate(sorted_edges):
#         if graph.has_edge(u, v):
#             graph.remove_edge(u, v)
        
#         num_components = nx.number_connected_components(graph)
#         if num_components > 2:
#             # コンポーネント数が2を超える直前の閾値を取得
#             threshold = sorted_edges[i][2]['weight']
#             break
            
#     return threshold

# def reduce_links_to_zero(graph, threshold):
#     """
#     グラフと閾値を与えて、閾値未満のリンクの重みを0にする関数。
#     ただし、全ノードの連結性を維持するため、MST（最大全域木）に含まれるエッジは
#     閾値未満であっても重みを0にせず保護する。
#     """
#     # 1. 最大全域木 (Maximum Spanning Tree) を計算して骨格を特定
#     if graph.number_of_edges() > 0:
#         mst = nx.maximum_spanning_tree(graph, weight='weight')
#         # MSTに含まれるエッジのセットを作成（高速検索用）
#         mst_edges = set()
#         for u, v in mst.edges():
#             mst_edges.add(tuple(sorted((u, v))))
#     else:
#         mst_edges = set()

#     # 変更対象のエッジをリストアップ
#     edges_to_modify = []
#     for u, v, data in graph.edges(data=True):
#         # 閾値未満 かつ MST（骨格）に含まれていないエッジのみ対象
#         if data['weight'] < threshold:
#             edge_key = tuple(sorted((u, v)))
#             if edge_key not in mst_edges:
#                 edges_to_modify.append((u, v))
            
#     # 重みを0に更新
#     for u, v in edges_to_modify:
#         graph[u][v]['weight'] = 0.0
        
#     return graph

# def print_graph(graph):
#     """
#     グラフを標準出力に出力する関数。
#     重みが0のエッジは出力しない。
#     """
#     for u, v, data in graph.edges(data=True):
#         # 重みが0より大きいエッジのみ出力
#         if data['weight'] > 0:
#             print(f"{u} {v} {data['weight']}")

# def main():
#     """
#     メインの処理を行う関数。
#     """
#     if len(sys.argv) != 3:
#         print("Usage: python reduce_graph.py <topology_file> <threshold>", file=sys.stderr)
#         sys.exit(1)
    
#     topology_file = sys.argv[1]
#     threshold_input = sys.argv[2]
    
#     G = load_graph(topology_file)
    
#     # グラフが空だった場合のチェック
#     if G.number_of_nodes() == 0:
#         print(f"Error: No valid data found in '{topology_file}'. Check format.", file=sys.stderr)
#         sys.exit(1)

#     # 閾値の決定
#     if threshold_input == 'value':
#         threshold = find_threshold_for_two_components(G.copy())
#         print(f"# Auto-detected threshold: {threshold}", file=sys.stderr)
#     else:
#         try:
#             threshold = float(threshold_input)
#         except ValueError:
#              print(f"Error: Threshold must be a number or 'value'. Got '{threshold_input}'", file=sys.stderr)
#              sys.exit(1)
    
#     # リンクの重みを0にする（MST保護付き）
#     G = reduce_links_to_zero(G, threshold)
    
#     # 結果出力
#     print_graph(G)

# if __name__ == "__main__":
#     main()









import sys
import networkx as nx

def load_graph(file_path):
    """
    トポロジファイルを読み込んでグラフを作成する関数。
    ここでは、エッジリスト形式を想定。
    """
    def convert_to_int(s):
        try:
            return int(float(s))
        except ValueError:
            raise ValueError(f"Node value {s} is not an integer or float convertible to integer.")

    G = nx.read_edgelist(file_path, nodetype=convert_to_int, data=(('weight', float),))
    return G

def find_threshold_for_two_components(graph):
    """
    コンポーネント数が2になる手前の閾値を見つける関数。
    """
    sorted_edges = sorted(graph.edges(data=True), key=lambda x: x[2]['weight'])
    for i, (u, v, data) in enumerate(sorted_edges):
        graph.remove_edge(u, v)
        num_components = nx.number_connected_components(graph)
        if num_components > 2:
            # コンポーネント数が2を超える直前の閾値
            threshold = sorted_edges[i - 1][2]['weight']
            break
    return threshold

def reduce_links(graph, threshold):
    """
    グラフと閾値を与えて、リンクを削減する関数。
    """
    edges_to_remove = [(u, v) for u, v, w in graph.edges(data='weight') if w < threshold]
    graph.remove_edges_from(edges_to_remove)
    return graph

def print_graph(graph):
    """
    グラフを標準出力に出力する関数。
    """
    for u, v, data in graph.edges(data=True):
        print(f"{u} {v} {data['weight']}")

def main():
    """
    メインの処理を行う関数。
    """
    if len(sys.argv) != 3:
        print("Usage: python reduce_graph.py <topology_file> <threshold>")
        sys.exit(1)
    
    topology_file = sys.argv[1]  # トポロジファイルのパス
    threshold = sys.argv[2]  # 閾値 ('value' または具体的な数値)
    
    G = load_graph(topology_file)
    
    if threshold == 'value':
        threshold = find_threshold_for_two_components(G.copy())
    else:
        threshold = float(threshold)
    
    G = reduce_links(G, threshold)
    print_graph(G)

if __name__ == "__main__":
    main()
