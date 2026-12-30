from time import *
from mip import Model, xsum, BINARY, minimize
from TSP_utilities import *
#========================================================================================================
def GG_STSP(folder, filename, n, relax, mode, add_root_node_cuts, LKH_start, timelimit):
    V = set(range(n))
    Edges = [(i, j) for (i, j) in product(V, V) if i < j]
    Edges_no_origin = [(i, j) for (i, j) in product(V - {0}, V - {0}) if i < j]
    d = read_instance(folder, filename, n, symmetry_flag=True)
    print(d)
    
    #model = Model(solver_name=CBC)
    model = Model(solver_name=GRB)
    model.verbose = 0
    # binary variables indicating if edge {i, j} is used in the route or not
    x = {}
    for (i, j) in Edges:
        x[i, j] = model.add_var(ub=1.0)
    # constraint: each city degree constraint
    for i in V:
        model += xsum(x[i, j] for j in V - {i} if i < j) + xsum(x[j, i] for j in V - {i} if j < i) == 2
    # objective function: minimize the total distance
    model.objective = minimize(xsum(d[i, j] * x[i, j] for (i, j) in Edges))

    if add_root_node_cuts:
        start_time = time()
        model.optimize()
        print('Original TSP bound: ', round(model.objective_value, 2))
        need_to_run_DFJ_separation = True
        cuts_counter = 0
        while need_to_run_DFJ_separation:
            subtours = find_DFJ_cuts(x, symmetric_flag=True)
            if len(subtours) == 0:
                need_to_run_DFJ_separation = False
                remove_nonbinding_DFJ_cuts(model, cuts_counter)
            else:
                for subtour in subtours:
                    cuts_counter += 1
                    model += xsum(x[i, j] for (i, j) in product(subtour, subtour) if i < j) <= len(subtour) - 1, 'DFJ_'+str(cuts_counter)
                model.optimize()
                print('New TSP bound: ', round(model.objective_value, 2), '  ', round(time() - start_time, 1), ' sec. # cuts: ', cuts_counter)
    # G-G one commodity flow constraints
    f = {}
    for (i, j) in Edges:
        f[i, j] = model.add_var()
        f[j, i] = model.add_var()
    if mode == 'm':
        for i in V - {0}:
            model += f[0, i] <= (n - 1) * x[0, i]
        for (i, j) in Edges_no_origin:
            model += f[i, j] + f[j, i] <= (n - 2) * x[i, j]
    else:
        for i in V - {0}:
            model += f[0, i] <= (n - 1) * x[0, i]
        for (i, j) in Edges_no_origin:
            model += f[i, j] + f[j, i] <= (n - 1) * x[i, j]
    for i in V - {0}:
        model += xsum(f[j, i] for j in V - {i}) == xsum(f[i, j] for j in V - {0, i}) + 1

    start_time = time()
    if not relax:
        UB = add_starting_solution(model, x, n, d, folder, filename, LKH_start, symmetry_flag=True)
        if not add_root_node_cuts:
            model.optimize()
        eliminate_variables(model, x, UB)
        make_binary(x)

        # MIP output enable below
        #model.verbose = 1
        model.max_mip_gap = 0.0
        model.max_mip_gap_abs = 0.99
        model.optimize(timelimit)
    print('Instance: ', filename)
    print('G-G Mode=', mode, ' status: %s route length %g' % (model.status, model.objective_value))
    print('CPU: ', round(time() - start_time, 1))
    if not relax:
        print('Gap: ', round(100 * model.gap, 2))
    print()
#========================================================================================================
def main_STSP():
    relax = True
    add_root_node_cuts = True
    LKH_start = True
    mode = 'm'
    timelimit = 7200
    GG_STSP('Symmetric', 'ch130', 130, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'xqf131', 131, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'qa194', 194, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'xqg237', 237, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'a280', 280, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'pma343', 343, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'd493', 493, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'rat575', 575, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'd657', 657, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'rat783', 783, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'LU980', 980, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'pr1002', 1002, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'U1060', 1060, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'vm1084', 1084, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_STSP('Symmetric', 'pcb1173', 1173, relax, mode, add_root_node_cuts, LKH_start, timelimit)
#========================================================================================================
if __name__ == "__main__":
    main_STSP()