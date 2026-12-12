### Compilation:

Execute `compile.sh`, or
`g++ -std=c++17 virus.cpp agent.cpp create_population.cpp epidemic.cpp statistical_areas.cpp main.cpp -fopenmp -o AMTRAC`

### Run the simulation:

Execute the compiled program, e.g. `./AMTRAC`

### Input file:

1. Place the network file to the directory `AmTraC_inputs`, rename file to `network.txt`
2. Set the parameter in input files (`.dat` files)
3. Copy the population file for corresponding state to the directory `AmTraC_inputs`
4. CCF related parameter can be set directly in `main.cpp`
5. For more information, refer to [AMTraC-19 Source Code](https://doi.org/10.5281/zenodo.10952279)

### Other parameters
|          | National  | NSW  | VIC  | WA  |
|----------|-----|-----|-----|-----|
| $\kappa$    | 0.00008 | 0.00025 | 0.00030 | 0.0008 |
| **Intervention timing** | NA  | 105  | 105  | 90 |
