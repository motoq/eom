CC = g++
CPPFLAGS = -g -Wall -I../../include \
                    -I/usr/include/eigen3
LFLAGS = -L../../build -L../../../../../../lib -leom -lsofa_c

OBJECTS := $(patsubst %.cpp,%.o,$(wildcard *.cpp))

interp_spacing : $(OBJECTS)
	$(CC) $(CFLAGS) -o interp_spacing $(OBJECTS) $(LFLAGS)

.PHONY : clean
clean :
	rm interp_spacing $(OBJECTS)
