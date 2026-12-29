"""Second arithmetic pass on all 249 rank 55 certificates."""
from raw54_check import group
import wide_check
import finite55_check
import edge55_check
import moving55_check


if __name__ == '__main__':
    group(55, 'wide55', wide_check.cases(55), 14)
    group(55, 'finite55', finite55_check.systems(), 82)
    group(55, 'edge55', edge55_check.systems(), 11)
    group(55, 'moving55', moving55_check.systems(), 142)
    print('All 249 common-denominator checks passed.')
