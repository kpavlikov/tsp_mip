import networkx as nx
import numpy as np
from itertools import product
from mip import BINARY
#-----------------------------------------------------------------------------------------------------------------------
def make_binary(x):
    for element in list(x.keys()):
        x[element].__setattr__('var_type', BINARY)
#-----------------------------------------------------------------------------------------------------------------------
def read_instance(folder, filename, n, symmetry_flag):
    d = np.zeros((n, n))
    V = set(range(n))
    temp = np.loadtxt(folder + '/' + filename + '.txt')
    if symmetry_flag:
        Edges = [(i, j) for (i, j) in product(V, V) if i < j]
        for (i, j) in Edges:
            d[i, j] = np.round(np.sqrt(np.square(temp[i, 1] - temp[j, 1]) + np.square(temp[i, 2] - temp[j, 2])))
    else:
        for i in range(0, len(temp)):
            j = i % n
            d[int((i - j) / n), j] = temp[i]
    return d
#-----------------------------------------------------------------------------------------------------------------------
def add_starting_solution(model, x, n, d, folder, filename, LKH_start, symmetry_flag):
    if LKH_start:
        solution = np.loadtxt(folder + '/' + filename + '_solution.txt')
        if len(solution) > 1:
            UB = solution[0]
            if symmetry_flag:
                model.start = [(x[min(round(solution[k]) - 1, round(solution[k + 1]) - 1), max(round(solution[k]) - 1, round(solution[k + 1]) - 1)], 1.0) for k in range(1, n)]
            else:
                model.start = [(x[round(solution[k]) - 1, round(solution[k + 1]) - 1], 1.0) for k in range(1, n)]
    else:
        # trivial warm start 0 -- 1 -- 2 -- ... -- n - 1 -- 0
        S = [i for i in range(0, n)]
        model.start = [(x[S[k], S[k + 1]], 1.0) for k in range(n - 1)]
        if symmetry_flag:
            UB = sum(d[S[k], S[k + 1]] for k in range(n - 1)) + d[0, S[n - 1]]
            model.start = [(x[0, S[n - 1]], 1.0)]
        else:
            UB = sum(d[S[k], S[k + 1]] for k in range(n - 1)) + d[S[n - 1], 0]
            model.start = [(x[S[n - 1], 0], 1.0)]
    print('UB: ', UB)
    return(UB)
#-----------------------------------------------------------------------------------------------------------------------
def remove_nonbinding_DFJ_cuts(model, cuts_counter):
    removed_DFJ_cuts = [cuts for cuts in range(1, cuts_counter + 1)
                        if abs(model.constr_by_name('DFJ_' + str(cuts)).expr.x) >= 0.0001]
    model.remove([model.constr_by_name('DFJ_' + str(cuts)) for cuts in removed_DFJ_cuts])
    print('Removed nonbinding DFJ cuts: ', len(removed_DFJ_cuts))
    print('Added DFJ cuts: ', cuts_counter - len(removed_DFJ_cuts))
#-----------------------------------------------------------------------------------------------------------------------
def eliminate_variables(model, x, UB):
    eliminated_variables_count = 0
    eliminated_variables = []
    number_of_variables = len(x.keys())
    for (u, v) in x.keys():
        if x[u, v].x <= 0.0001:
            if x[u, v].rc >= UB - model.objective_value:
                eliminated_variables_count += 1
                eliminated_variables.append({u, v})
                model += x[u, v] == 0
    print('Variables eliminated: ', eliminated_variables_count, ', ', round(100 * eliminated_variables_count / number_of_variables, 2), '%')
    return eliminated_variables
#-----------------------------------------------------------------------------------------------------------------------
def find_DFJ_cuts(x, symmetric_flag):
    G = nx.Graph()
    subtours = []
    if symmetric_flag:
        for (u, v) in x.keys():
            if x[u, v].x >= 0.00001:
                G.add_edge(u, v, capacity=x[u, v].x)
    else:
        for (u, v) in x.keys():
            if u < v:
                if x[u, v].x + x[v, u].x >= 0.00001:
                    G.add_edge(u, v, capacity=x[u, v].x + x[v, u].x)
    T = nx.gomory_hu_tree(G)
    for (i, j) in T.edges:
        cut_value = T[i][j]['weight']
        if cut_value <= 1.99:
            T.remove_edge(*(i, j))
            U, V = tuple(nx.connected_components(T))
            T.add_edge(i, j, weight=cut_value)
            if len(U) <= len(V):
                subtours.append(U)
            else:
                subtours.append(V)
    return subtours
#-----------------------------------------------------------------------------------------------------------------------