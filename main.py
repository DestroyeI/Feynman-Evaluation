import sympy as sp
from sympy.parsing.sympy_parser import parse_expr
import re

def main():
	diracMatrices = ["Uu", "sk+m", "Uv", "sa+m", "Ub", "Lbu"]
	diracMatrices = resolvegMatrix(diracMatrices)
	diracMatrices = splitMatrixTerms(diracMatrices)
	diracMatrices = [evalWrapped(m) for m in diracMatrices]
	print(diracMatrices)

	denominators = ["-q+a-m", "-q+k-m","q**2"]
	print(getDelta(denominators))
# give values integrating over
# Extract ell for use in numerator


def evalWrapped(dMatrices):
    if re.match(r"^(UL|LU)", dMatrices[0][0] + dMatrices[-1][0]):
        internal = dMatrices[1:-1]
        mass = [m for m in internal if m == "m"]
        internal = [m for m in internal if m != "m"]

        expr = ""
        inter = "*".join(internal)
        interR = "*".join(internal[::-1])
        match len(internal):
            case 0:
                expr = "d*I"
            case 1:
                expr = f"2*(E-1)*[{internal[0]}]"
            case 2:
                expr = f"2*[{interR}]-2*E*[{inter}]"
            case 3:
                expr = f"2*E*[{inter}]-2*[{interR}]"
            case _:
                print(f"Number of internal matrices unprogrammed: {len(internal)} matrices")
                return False
        expr = f"m**{len(mass)}*({expr})"
        return expr
    DMs = "*".join(dMatrices)
    return f"[{DMs}]"

def resolvegMatrix(dMatrices):
	for g in dMatrices:
		if g[0] == "L":
			i = dMatrices.index(f"U{g[1]}")
			if i == -1:
				dMatrices[dMatrices.index(f"U{g[2]}")] = f"L{g[1]}"
			dMatrices[i] = f"L{g[2]}"
	return [m for m in dMatrices if not re.match(r"^L..$", m)]

def splitMatrixTerms(dMatrices):
	multiterm = -1
	for i in range(len(dMatrices)):
		if re.search(r"(\+|\-)", dMatrices[i]):
			multiterm = i
			break

	if multiterm >= 0:
		splitTerms = re.split(r"(\+|\-)", dMatrices[multiterm])
		splitTerms = [x for x in splitTerms if not re.search(r"(\+|\-)", x)]
		terms = []
		for i in range(len(splitTerms)):
			terms.append([])
			for j in range(len(dMatrices)):
				if j == multiterm:
					terms[i].append(splitTerms[i])
				else:
					terms[i].append(dMatrices[j])

		finalTerms = []
		for i in range(len(terms)):
			finalTerms = [*finalTerms, *splitMatrixTerms(terms[i])]
		
		return finalTerms
	return [dMatrices]


def getDelta(denominators):
	feynparams = ["u", "v", "w", "x", "y", "z"]
	
	pattern = r"^(?P<momentum>\-?q\+?(\*\*2)?(?P<xmomenta>.*?))(-m)?$"
	matches = []
	
	for i in range(len(denominators)):
		matches.append(re.match(pattern, denominators[i]));
	
	z = "1"
	lastP = ""
	for i in range(len(denominators)):
		if denominators[i][-1] == "m":
			denominators[i] = "(" + denominators[i] + ")*(" + denominators[i].replace("-m", "+m") + ")"
		if i == len(denominators) - 1:
			denominators[i] = f"({z})*({denominators[i]})"
		else:
			denominators[i] = feynparams[i] + "*(" + denominators[i] + ")"
			z += "-" + feynparams[i]
	
	
	l = "q"
	for i in range(len(matches)):
		if matches[i] and matches[i].group("xmomenta"):
			neg = "1"
			if matches[i].group("momentum")[0] == "-":
				neg = "-" + neg
			l += "+" + feynparams[i] + "*(" + neg + ")*(" + matches[i].group("xmomenta") + ")"
	
	den = sp.expand(parse_expr("+".join(denominators)))
	den = den - parse_expr(l)**2
	m, k, a = sp.symbols("m k a")
	return sp.collect(sp.simplify(sp.expand(den*(-1))), [m, k, a])


main()