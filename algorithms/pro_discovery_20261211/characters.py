"""Two exact complete native colour characters at arbitrary SU(N)."""
from functools import cache
from math import factorial

from cochain_dimensions import colour_traces
from review_cochain_dimensions import alternant,colour,permutations_by_type,shapes,squared_type,subtypes


@cache
def positive_letters(cycles,first,second):
    if first<0 or second<0:return 0
    if not cycles:return int(first==0 and second==0)
    size,*rest=cycles
    return sum(positive_letters(tuple(rest),first-a,second-b)
               for a in range(0,first+1,size) for b in range(0,second+1,size) if a or b)


@cache
def finite_colour(colours,cycles):
    if not colours or colours>=sum(cycles):return colour(0,cycles)
    ordinary=transpose=0
    squared=squared_type(cycles)
    for partition in shapes(sum(cycles),colours,sum(cycles)):
        partition=tuple(value for value in partition if value)
        if partition[0]<len(partition):
            partition=tuple(sum(value>j for value in partition) for j in range(partition[0]))
        ordinary+=alternant(partition,cycles)**2
        transpose+=alternant(partition,squared)
    for smaller,multiplicity in subtypes(cycles).items():
        if smaller!=cycles:
            first,second=finite_colour(colours,smaller)
            ordinary-=multiplicity*first
            transpose-=multiplicity*second
    return ordinary,transpose


@cache
def colour_engine(repository):
    return colour_traces(repository)


@cache
def character_pair(repository,colours,shape,length,highest=True):
    first,second=shape
    total=[0,0]
    trace=colour_engine(repository)
    for cycles,size in permutations_by_type(length).items():
        ordinary,reverse=trace(colours or max(1,length),cycles)
        checked,transpose=finite_colour(colours,cycles)
        if (ordinary,reverse)!=(checked,(-1)**length*transpose):
            raise ArithmeticError("Independent native colour characters disagree")
        letters=positive_letters(cycles,first,second)
        if highest:letters-=positive_letters(cycles,first+1,second-1)
        scalar=size*(-1)**(length-len(cycles))*letters
        total[0]+=scalar*(ordinary-reverse)
        total[1]+=scalar*(ordinary+reverse)
    result=[]
    for value in total:
        dimension,remainder=divmod(value,2*factorial(length))
        if remainder or dimension<0:raise ArithmeticError("A complete native multiplicity is invalid")
        result.append(dimension)
    return tuple(result)


def scan(repository,colours,minimum,maximum):
    if colours<3 or not 1<=minimum<=maximum<=29:
        raise ValueError("A complete native SU(N),N>=3 window of totaldegree one through twentynine is required")
    records=[]
    for degree in range(minimum,maximum+1):
        for second in range(degree//2,-1,-1):
            shape=(degree-second,second)
            lengths=[list(character_pair(repository,colours,shape,length,False)+character_pair(repository,0,shape,length,False))
                     for length in range(degree+1)]
            indices=[sum((-1)**length*row[column] for length,row in enumerate(lengths)) for column in range(4)]
            records.append(dict(dotted=shape,length_dimensions=lengths,euler_characteristics=indices))
    return dict(colours=colours,total_dotted_degree=[minimum,maximum],theta_degrees=[0,0,0],
                column_order=["finite_negative","finite_positive","stable_negative","stable_positive"],
                dominant_charges=len(records),ordinary_charges=sum(1 if row["dotted"][0]==row["dotted"][1] else 2 for row in records),
                charges=records)
