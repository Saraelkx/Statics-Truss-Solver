import math

def _gaussian_elimination(A, b):
    n = len(b)
    M = [A[i][:] + [b[i]] for i in range(n)]

    for col in range(n):
        max_row = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[max_row] = M[max_row], M[col]

        pivot = M[col][col]
        if abs(pivot) < 1e-12:
            raise ValueError(
                f"Singular system at column {col}. "
                "Check that the truss is statically determinate (m + r = 2j), "
                "properly supported, and has no duplicate members."
            )

        for row in range(col + 1, n):
            factor = M[row][col] / pivot
            for k in range(col, n + 1):
                M[row][k] -= factor * M[col][k]

    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] /= M[i][i]

    return x

def solve_truss(joints, members, supports, loads):
    joint_names = list(joints)
    n_joints    = len(joint_names)
    n_members   = len(members)
    joint_idx   = {name: k for k, name in enumerate(joint_names)}

    reaction_dofs = []
    for jname, stype in supports.items():
        stype = stype.lower()
        if stype == "pin":
            reaction_dofs.append((jname, "x"))
            reaction_dofs.append((jname, "y"))
        elif stype == "roller_x":
            reaction_dofs.append((jname, "x"))
        elif stype == "roller_y":
            reaction_dofs.append((jname, "y"))
        else:
            raise ValueError(
                f"Unknown support type '{stype}' at joint '{jname}'. "
                "Use 'pin', 'roller_x', or 'roller_y'."
            )

    n_reactions = len(reaction_dofs)
    n_unknowns  = n_members + n_reactions
    n_equations = 2 * n_joints

    if n_unknowns != n_equations:
        raise ValueError(
            f"Truss is not statically determinate.\n"
            f"  Members (m)            : {n_members}\n"
            f"  Reaction components (r): {n_reactions}\n"
            f"  m + r                  : {n_unknowns}\n"
            f"  2 × joints  (2j)       : {n_equations}\n"
            f"Need m + r = 2j for a determinate truss."
        )

    member_idx = {}
    for i, (a, b) in enumerate(members):
        member_idx[(a, b)] = i
        member_idx[(b, a)] = i

    reaction_col = {dof: n_members + i for i, dof in enumerate(reaction_dofs)}

    A = [[0.0] * n_unknowns for _ in range(n_equations)]
    b = [0.0] * n_equations

    for a, c in members:
        col    = member_idx[(a, c)]
        xa, ya = joints[a]
        xc, yc = joints[c]
        L      = math.hypot(xc - xa, yc - ya)
        if L < 1e-12:
            raise ValueError(f"Member ({a}, {c}) has zero length.")
        cx = (xc - xa) / L
        cy = (yc - ya) / L

        ka = joint_idx[a]
        kc = joint_idx[c]
        A[2*ka    ][col] += cx
        A[2*ka + 1][col] += cy
        A[2*kc    ][col] -= cx
        A[2*kc + 1][col] -= cy

    for (jname, axis), col in reaction_col.items():
        k = joint_idx[jname]
        if axis == "x":
            A[2*k    ][col] += 1.0
        else:
            A[2*k + 1][col] += 1.0

    for jname, (fx, fy) in loads.items():
        k = joint_idx[jname]
        b[2*k    ] -= fx
        b[2*k + 1] -= fy

    solution = _gaussian_elimination(A, b)

    member_forces = {(a, c): solution[i] for i, (a, c) in enumerate(members)}

    reactions = {}
    for (jname, axis), col in reaction_col.items():
        reactions.setdefault(jname, {})
        reactions[jname]["R" + axis] = solution[col]

    return member_forces, reactions

def print_results(member_forces, reactions, units="kN", tol=1e-6):
    w = 54
    print("\n" + "=" * w)
    print("  MEMBER FORCES")
    print(f"  {'Member':<18} {f'Force ({units})':>12}  State")
    print("-" * w)
    for (a, c), F in member_forces.items():
        state = "Zero-force" if abs(F) < tol else ("Tension" if F > 0 else "Compression")
        print(f"  {a} — {c:<15}  {F:>12.4f}  {state}")
    print("=" * w)
    print("\n  SUPPORT REACTIONS")
    print(f"  {'Joint':<10} {'Component':<10} {f'Force ({units})':>12}")
    print("-" * w)
    for jname, comps in reactions.items():
        for comp, val in comps.items():
            print(f"  {jname:<10} {comp:<10} {val:>12.4f}")
    print("=" * w + "\n")



# STUFF TO EDIT IS HERE*********************************************************************************************************
if __name__ == "__main__":

    h = 3 * math.sin(math.radians(60))   # fill in height of truss; comment this line out if truss is not at fixed height

    # WRITE COORDINATES FOR EACH JOINT
    joints = {
        "A": (0.0, 0.0),
    "B": (3.0, 0.0),
    "C": (6.0, 0.0),
    "D": (9.0, 0.0),
    "E": (12.0, 0.0),

    "F": (1.5, 2.0),
    "G": (4.5, 2.0),
    "H": (7.5, 2.0),
    "I": (10.5, 2.0),
    }

    # WRITE EACH MEMBER 
    members = [
        # Bottom chord
    ("A", "B"), ("B", "C"), ("C", "D"), ("D", "E"),

    # Top chord
    ("F", "G"), ("G", "H"), ("H", "I"),

    # Diagonals
    ("A", "F"), ("F", "B"),
    ("B", "G"), ("G", "C"),
    ("C", "H"), ("H", "D"),
    ("D", "I"), ("I", "E"),
    ]
    # Which joint has pin or roller support
    supports = {
        "A": "pin",       # Ax, Ay unknown
        "E": "roller_y",  # Ey unknown only
    }
    # Manually write any additional load NOT INCLUDING SUPPORTS (ex: the 9KN cargo)
    loads = {
        "B": (0.0, -4.5),
        "D": (0.0, -4.5),

    }

    # ignore
    member_forces, reactions = solve_truss(joints, members, supports, loads)
    print_results(member_forces, reactions, units="kN")