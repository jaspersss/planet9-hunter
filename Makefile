CC = clang
CFLAGS = -O3 -fno-math-errno -mcpu=native -Wall -Wextra -std=c17
LDFLAGS = -framework Accelerate -lm

TARGET = planet_hunter
SRCS = src/main.c src/phase_a_stacker.c src/phase_b_verifier.c

all: $(TARGET)

$(TARGET): $(SRCS)
	$(CC) $(CFLAGS) $(SRCS) -o $(TARGET) $(LDFLAGS)

clean:
	rm -f $(TARGET)
