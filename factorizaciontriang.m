function [X] = factorizaciontriang(M,N)
%M = sistema de ecuaciones a reducir
%N = Número de incógnitas del sistema
A = M(:,1:N);
if det(A)== 0
    fprintf("El determinante de la matriz a reducir es cero. \nEl sistema no tiene solución o su solución no es única\n");
else

    B = M(:,N+1);

    for i = 1:N-1 %llega a N-1 porque la última fila del sistema reducido tiene un elemento
            for k = i+1:N
                m = A(k,i)/A(i,i);
                for j = i:N
                    A(k,j) = A(k,j) - m*A(i,j);
                end
                A(k,i) = m;
            end
    end
    
    %Se extraen los valores requeridos para U y L a partir de A
    U = triu(A);
    L = eye(N)+ tril(A,-1);

    %Paso 1: Hallar Y (Sustitución progresiva)
    My = [L B];
    Y = zeros(N,1); 
    Y(1) = My(1, N+1);

    for i = 2:N %Comienza a partir de la fila 2
        s = 0;
        for j = 1:i-1 %Va hasta i-1 porque es el número de iteraciones necesarias para ese paso 
          s = s + My(i,j)*Y(j);
        end
        Y(i) = (My(i,N+1) - s);
    end

    %Paso 2: Hallar X (Sustitución regresiva)
    Mx = [U Y];
    X = zeros(N,1);
    X(N)= Mx(N,N+1)/Mx(N,N);

    for i = N-1:-1:1 
        s = 0;
        for j = N:-1:i+1
            s = s + Mx(i,j)*X(j);
        end
        X(i)=(Mx(i,N+1) - s)/Mx(i,i);
    end
end 
end

