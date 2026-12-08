"""Compute the registered negative rectangle cochain dimensions at every possibly exceptional colour."""
from functools import cache
from math import factorial

from cochain_dimensions import colour_traces
from pure_dotted_index_scan import positive_letters
from review_cochain_dimensions import alternant, colour, permutations_by_type, shapes, squared_type, subtypes


@cache
def finite_colour(n,cycles):
    if not n or n>=sum(cycles):
        return colour(0,cycles)
    ordinary=transpose=0
    square=squared_type(cycles)
    for row in shapes(sum(cycles),n,sum(cycles)):
        row=tuple(i for i in row if i)
        if row[0]<len(row):
            # The sign representation squares to one, and a squared permutation is even.
            row=tuple(sum(k>j for k in row) for j in range(row[0]))
        ordinary+=alternant(row,cycles)**2
        transpose+=alternant(row,square)
    for smaller,count in subtypes(cycles).items():
        if smaller!=cycles:
            u,v=finite_colour(n,smaller)
            ordinary-=count*u
            transpose-=count*v
    return ordinary,transpose


def dimensions(repository, n, shape, length):
    a,b=shape
    total=0
    trace=colour_traces(repository)
    for cycles,size in permutations_by_type(length).items():
        ordinary,reverse=trace(n or max(1,length),cycles)
        independent,transpose=finite_colour(n,cycles)
        if (ordinary,reverse)!=(independent,(-1)**length*transpose):
            raise ArithmeticError("The two colour characters differ")
        value=positive_letters(cycles,a,b)-positive_letters(cycles,a+1,b-1)
        total+=size*(-1)**(length-len(cycles))*value*(ordinary-reverse)
    result,remainder=divmod(total,2*factorial(length))
    if remainder or result<0:
        raise ArithmeticError("Invalid negative rotation multiplicity")
    return result
