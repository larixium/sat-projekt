import subprocess
from argparse import ArgumentParser
from itertools import combinations


ALPHABET = "ACGT"
WORD_LENGTH = 8
NR_LETTERS = 4


def load_instance(input_file_name):
    # read the number of DNA words to be found
    global NR_WORDS, NR_X_VAR, NR_GC_VAR, NR_DIFF_VAR, NR_RC_VAR

    with open(input_file_name, "r") as file:
        NR_WORDS = int(next(file))

    if NR_WORDS < 1:
        raise ValueError("The number of words must be positive.")

    NR_X_VAR = NR_WORDS * WORD_LENGTH * NR_LETTERS
    NR_GC_VAR = NR_WORDS * WORD_LENGTH
    NR_DIFF_VAR = NR_WORDS * (NR_WORDS-1) // 2 * WORD_LENGTH
    NR_RC_VAR = NR_WORDS * (NR_WORDS+1) // 2 * WORD_LENGTH

    return NR_WORDS


def encode(instance):
    # given the instance, create a cnf formula
    # also return the total number of variables used

    # variables X(i,p,b) encode that word i has letter b at position p
    # variables GC(i,p) encode that word i has C or G at position p
    # variables Diff(i,j,p) indicate a required difference at position p
    # variables RC(i,j,p) indicate a required reverse-complement difference

    cnf = []
    nr_vars = NR_X_VAR + NR_GC_VAR + NR_DIFF_VAR + NR_RC_VAR

    # at least one letter at each position
    for i in range(NR_WORDS):
        for p in range(WORD_LENGTH):
            clause = []
            for b in range(NR_LETTERS):
                clause.append(pos_to_xID(i,p,b))
            clause.append(0)
            cnf.append(clause)

    # at most one letter at each position
    for i in range(NR_WORDS):
        for p in range(WORD_LENGTH):
            for b1 in range(NR_LETTERS):
                for b2 in range(b1+1, NR_LETTERS):
                    cnf.append([-pos_to_xID(i,p,b1),
                                -pos_to_xID(i,p,b2), 0])

    # GC(i,p) is true only if there is C or G at position p
    for i in range(NR_WORDS):
        for p in range(WORD_LENGTH):
            cnf.append([-pos_to_gcID(i,p),
                        pos_to_xID(i,p,1),
                        pos_to_xID(i,p,2), 0])

            cnf.append([-pos_to_xID(i,p,1),
                        pos_to_gcID(i,p), 0])

            cnf.append([-pos_to_xID(i,p,2),
                        pos_to_gcID(i,p), 0])

    # each word contains exactly 4 letters from {C,G}
    for i in range(NR_WORDS):
        gc_variables = []
        for p in range(WORD_LENGTH):
            gc_variables.append(pos_to_gcID(i,p))

        at_most(cnf, gc_variables, 4)
        at_least(cnf, gc_variables, 4)

    # if Diff(i,j,p) is true, words i and j
    # cannot contain the same letter at position p
    for i in range(NR_WORDS):
        for j in range(i+1, NR_WORDS):
            for p in range(WORD_LENGTH):
                for b in range(NR_LETTERS):
                    cnf.append([-pos_to_diffID(i,j,p),
                                -pos_to_xID(i,p,b),
                                -pos_to_xID(j,p,b), 0])

    # each pair of distinct words differs in at least 4 positions
    for i in range(NR_WORDS):
        for j in range(i+1, NR_WORDS):
            diff_variables = []
            for p in range(WORD_LENGTH):
                diff_variables.append(pos_to_diffID(i,j,p))

            at_least(cnf, diff_variables, 4)

    # if RC(i,j,p) is true, the reversed word i
    # and complemented word j differ at position p
    for i in range(NR_WORDS):
        for j in range(i, NR_WORDS):
            for p in range(WORD_LENGTH):
                for b in range(NR_LETTERS):
                    cnf.append([-pos_to_rcID(i,j,p),
                                -pos_to_xID(i,WORD_LENGTH-1-p,b),
                                -pos_to_xID(j,p,NR_LETTERS-1-b), 0])

    # reverse and complement of any two words
    # differ in at least 4 positions, including i == j
    for i in range(NR_WORDS):
        for j in range(i, NR_WORDS):
            rc_variables = []
            for p in range(WORD_LENGTH):
                rc_variables.append(pos_to_rcID(i,j,p))

            at_least(cnf, rc_variables, 4)

    return (cnf, nr_vars)


def pos_to_xID(i, p, b):
    return i*WORD_LENGTH*NR_LETTERS + p*NR_LETTERS + b + 1


def pos_to_gcID(i, p):
    # GC variables are indexed after X variables
    return NR_X_VAR + i*WORD_LENGTH + p + 1


def pos_to_diffID(i, j, p):
    # enumerate pairs of words where i < j
    pair = i*(2*NR_WORDS-i-1)//2 + j-i-1

    # Diff variables are indexed after X and GC variables
    return NR_X_VAR + NR_GC_VAR + pair*WORD_LENGTH + p + 1


def pos_to_rcID(i, j, p):
    # enumerate pairs of words where i <= j
    pair = i*(2*NR_WORDS-i+1)//2 + j-i

    # RC variables are indexed after X, GC and Diff variables
    return NR_X_VAR + NR_GC_VAR + NR_DIFF_VAR + pair*WORD_LENGTH + p + 1


def at_most(cnf, variables, limit):
    # at most 'limit' variables can be true
    # forbid all combinations of limit+1 true variables
    for group in combinations(variables, limit+1):
        clause = []
        for v in group:
            clause.append(-v)
        clause.append(0)
        cnf.append(clause)


def at_least(cnf, variables, limit):
    # at least 'limit' variables must be true
    # forbid all combinations of n-limit+1 false variables
    for group in combinations(variables, len(variables)-limit+1):
        clause = []
        for v in group:
            clause.append(v)
        clause.append(0)
        cnf.append(clause)


def call_solver(cnf, nr_vars, output_name, solver_name, verbosity):
    # print CNF into formula.cnf in DIMACS format
    with open(output_name, "w") as file:
        file.write("p cnf " + str(nr_vars) + " " + str(len(cnf)) + '\n')

        for clause in cnf:
            file.write(' '.join(str(lit) for lit in clause) + '\n')

    # call the solver and return the output
    return subprocess.run(
        ['./' + solver_name,
         '-model',
         '-verb=' + str(verbosity),
         output_name],
        stdout=subprocess.PIPE
    )


def print_result(result):
    # print the whole output of the SAT solver
    for line in result.stdout.decode('utf-8').split('\n'):
        print(line)

    # returncode for SAT is 10, for UNSAT is 20
    if result.returncode == 20:
        return

    if result.returncode != 10:
        raise RuntimeError("The solver did not return SAT or UNSAT.")

    # parse the model from the output of the solver
    model = set()

    for line in result.stdout.decode('utf-8').split('\n'):
        if line.startswith("v"):
            for v in line.split()[1:]:
                if int(v) > 0:
                    model.add(int(v))

    print()
    print("##################################################################")
    print("############### Human readable result of DNA words ###############")
    print("##################################################################")
    print()

    # decode the meaning of the assignment
    words = []

    for i in range(NR_WORDS):
        word = ""

        for p in range(WORD_LENGTH):
            for b in range(NR_LETTERS):
                if pos_to_xID(i,p,b) in model:
                    word += ALPHABET[b]

        words.append(word)
        print("Word " + str(i+1) + ": " + word)

    print()
    print("Number of words: " + str(len(words)))

    # check whether the decoded solution satisfies all conditions
    if validate(words):
        print("The solution is valid.")
    else:
        raise RuntimeError("The solution is invalid.")


def hamming_distance(a, b):
    distance = 0

    for p in range(WORD_LENGTH):
        if a[p] != b[p]:
            distance += 1

    return distance


def complement(word):
    letters = {"A": "T", "T": "A", "C": "G", "G": "C"}
    result = ""

    for b in word:
        result += letters[b]

    return result


def validate(words):

    if len(words) != NR_WORDS:
        return False

    for word in words:
        if len(word) != WORD_LENGTH:
            return False

        for b in word:
            if b not in ALPHABET:
                return False

    for word in words:
        count = 0

        for b in word:
            if b == 'C' or b == 'G':
                count += 1

        if count != 4:
            return False

    for i in range(NR_WORDS):
        for j in range(i+1, NR_WORDS):
            if hamming_distance(words[i], words[j]) < 4:
                return False

    for i in range(NR_WORDS):
        for j in range(i, NR_WORDS):
            if hamming_distance(words[i][::-1],
                                complement(words[j])) < 4:
                return False

    return True


if __name__ == "__main__":

    parser = ArgumentParser()

    parser.add_argument(
        "-i",
        "--input",
        default="input.in",
        type=str,
        help="The instance file."
    )

    parser.add_argument(
        "-o",
        "--output",
        default="formula.cnf",
        type=str,
        help="Output file for the DIMACS format."
    )

    parser.add_argument(
        "-s",
        "--solver",
        default="glucose-syrup",
        type=str,
        help="The SAT solver to be used."
    )

    parser.add_argument(
        "-v",
        "--verb",
        default=1,
        type=int,
        choices=range(0,2),
        help="Verbosity of the SAT solver used."
    )

    args = parser.parse_args()

    # get the input instance
    instance = load_instance(args.input)

    # encode the problem to create a CNF formula
    cnf, nr_vars = encode(instance)

    # call the solver and get the result
    result = call_solver(cnf, nr_vars, args.output,
                         args.solver, args.verb)

    # interpret the result and print it in a human-readable format
    print_result(result)
