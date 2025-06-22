# MaximumkTauClique

This project provides C++ implementations and tools for solving the Maximum k-Tau Clique problem. The build system uses CMake.

## Requirements

- C++20 compliant compiler (e.g., GCC 10+, Clang 11+)
  - MSVC may not be able to compile this project.
- CMake 3.22 or newer

A modern toolchain is recommended on Linux, macOS, or Windows.

## Build Instructions

1. **Clone the repository**
    ```bash
    git clone https://github.com/Jakoers/FastMaxUC.git
    ```

2. **Enter the project directory**
    ```bash
    cd FastMaxUC
    ```

3. **Configure the project with CMake**

    To enable the optional `LOGPROB` feature:
    ```bash
    cmake -DLOGPROB=ON .
    ```

    Or configure without it:
    ```bash
    cmake .
    ```

4. **Build the project**
    ```bash
    cmake --build .
    ```

5. **Run the executables**

    - To find the maximum $\tau$-clique:
        ```bash
        ./bin/FastMaxUC /path/to/dataset -t [tau] -a 0
        ```

    - To save the dataset in binary format:
        ```bash
        ./bin/FastMaxUC /path/to/dataset -s /path/to/save/
        ```

    - To check if a solution is a $\tau$-clique using `CheckAns`:
        ```bash
        ./bin/CheckAns /path/to/dataset [solution] [tau]
        ```
        The `solution` should be a comma-separated list, e.g.:
        ```
        1,2,3,4,5
        ```

6. **Testing**

    To run the built-in tests after building, use your preferred CTest or test runner as configured in the project.
