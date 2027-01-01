import argparse
from .experiments import run_all


def main():
    parser=argparse.ArgumentParser(description='Reproduce the fiber bundle project')
    parser.add_argument('--profile',choices=['full','quick'],default='full')
    parser.add_argument('--out',default='results')
    args=parser.parse_args()
    run_all(args.out,args.profile)


if __name__=='__main__':
    main()
