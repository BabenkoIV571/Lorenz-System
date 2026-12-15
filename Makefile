lorenz: lorenz.cpp
	clang++ -std=c++17 lorenz.cpp -o lorenz

clean:
	rm -f lorenz

.PHONY: clean
