"""Command-line examples; scientific code lives in the importable modules."""
import argparse

def main():
    parser=argparse.ArgumentParser(description='Adaptmark research examples')
    parser.add_argument('workflow',choices=['baseline','priorities','digitize'])
    parser.add_argument('--output',default='outputs')
    parser.add_argument('--quick',action='store_true',help='Small smoke run for priorities, not a final analysis')
    args=parser.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    if args.workflow=='digitize':
        from .digitization import export_digitization
        print(export_digitization(args.output).to_string(index=False))
    elif args.workflow=='baseline':
        from .workflows import run_example
        result=run_example(args.output); print(f"Modeled gain: {result['gain_opt']:.4f} months")
    else:
        from .workflows import run_priority
        kwargs=dict(n_large=5000,n_boot=40,reps=10) if args.quick else {}
        _,_,coverage=run_priority(args.output,**kwargs); print(coverage.to_string(index=False))
    print(f'Outputs saved in {args.output}')

if __name__=='__main__': main()
