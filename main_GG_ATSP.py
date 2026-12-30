from time import *
from mip import Model, xsum, BINARY, minimize, ConstrsGenerator, CutPool
from TSP_utilities import *
#========================================================================================================
def GG_ATSP(folder, filename, n, relax, mode, add_root_node_cuts, LKH_start, timelimit):
    V = set(range(n))
    Arcs_no_depot = [(i, j) for (i, j) in product(V - {0}, V - {0}) if i != j]
    Arcs = [(i, j) for (i, j) in product(V, V) if i != j]
    d = read_instance(folder, filename, n, symmetry_flag=False)
    print(d)

    #model = Model(solver_name=CBC)
    model = Model(solver_name=GRB)
    model.verbose = 0
    # variables indicating if arc (i, j) is used in the route or not
    x = {}
    for (i, j) in Arcs:
        x[i, j] = model.add_var()
    # constraint: each city degree constraints
    for i in V:
        model += xsum(x[i, j] for j in V - {i}) == 1
        model += xsum(x[j, i] for j in V - {i}) == 1
    # objective function: minimize the total distance
    model.objective = minimize(xsum(d[i, j] * x[i, j] for (i, j) in Arcs))

    if add_root_node_cuts:
        start_time = time()
        model.optimize()
        print('Original TSP bound: ', round(model.objective_value, 2))
        need_to_run_DFJ_separation = True
        cuts_counter = 0
        while need_to_run_DFJ_separation:
            subtours = find_DFJ_cuts(x, symmetric_flag=False)
            if len(subtours) == 0:
                need_to_run_DFJ_separation = False
                remove_nonbinding_DFJ_cuts(model, cuts_counter)
            else:
                for subtour in subtours:
                    cuts_counter += 1
                    model += xsum(x[i, j] for (i, j) in product(subtour, subtour) if i != j) <= len(subtour) - 1, 'DFJ_'+str(cuts_counter)
                model.optimize()
                print('New TSP bound: ', round(model.objective_value, 2), '  ', round(time() - start_time, 1), ' sec. # cuts: ', cuts_counter)
    f = {}
    for (i, j) in Arcs:
        f[i, j] = model.add_var()
    if mode == 'm':
        for (i, j) in Arcs_no_depot:
            model += f[i, j] <= (n - 3) * x[i, j]
        for i in V - {0}:
            model += (n - 2) * x[0, i] + xsum(f[j, i] for j in V - {0, i}) == 1 - x[i, 0] + xsum(f[i, j] for j in V - {0, i})
    else:
        for (i, j) in Arcs:
            model += f[i, j] <= (n - 1) * x[i, j]
        for i in V - {0}:
            model += xsum(f[j, i] for j in V - {i}) == 1 + xsum(f[i, j] for j in V - {0, i})
    start_time = time()
    if not relax:
        UB = add_starting_solution(model, x, n, d, folder, filename, LKH_start, symmetry_flag=False)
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
    print('G-G Mode=' + mode + ' status: %s route length %g' % (model.status, model.objective_value))
    print('CPU: ', round(time() - start_time, 1))
    if not relax:
        print('Gap: ', round(100 * model.gap, 2))
    print()
#========================================================================================================
def main_ATSP():
    relax = False
    mode = ''
    add_root_node_cuts = True
    LKH_start = True
    timelimit = 7200
    GG_ATSP('realfiles', 'dc112', 112, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_ATSP('realfiles', 'dc126', 126, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_ATSP('realfiles', 'dc134', 134, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_ATSP('realfiles', 'dc176', 176, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_ATSP('realfiles', 'dc188', 188, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_ATSP('realfiles', 'dc563', 563, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_ATSP('realfiles', 'dc849', 849, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_ATSP('realfiles', 'dc895', 895, relax, mode, add_root_node_cuts, LKH_start, timelimit)
    GG_ATSP('realfiles', 'dc932', 932, relax, mode, add_root_node_cuts, LKH_start, timelimit)
#========================================================================================================
if __name__ == "__main__":
    main_ATSP()