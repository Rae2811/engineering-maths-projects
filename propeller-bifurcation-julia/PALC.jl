#use dx/dt to find next timestep 
#at that point, go orthogonal and spam solutions until back on linewidth
#import various data
#plot 
#compare to BifurcationKit


function f(h,v) # h is horiz, p is vert
    x = h
    p = v
    return x^2 + x + p
end

function get_gradient(h,v) # find grad
    grad = (f(h+1e-8,v)-f(h,v))/1e-8
    return grad
end

function guess(old_h,old_v) #take step size of 0,1 find new x and y
    new_h = old_h + 0.1
    new_v = old_v + get_gradient(old_h,old_v)*(new_h-old_h)
    return new_h, new_v
end


function check_true(h,v) 
    # check if the existing solution coords are valid within tolerance
    if abs(f(h,v)) < 0.01 
        return true
    else 
        return false
    end
end

function correct(h,v)
        old_h = new_h = h
        old_v = new_v = v
        i = 0
        while check_true(new_h,new_v) == false # if coords are invalid,
            # go orthogonal, keep guessing every 1e-8 till coords valid
            new_h = old_h - f(old_h,old_v)*(1/get_gradient(old_h,old_v))
            new_v = old_v + (-1/get_gradient(old_h,old_v))*(new_h-old_h)
            check_true(new_h,new_v)
            println(f(new_h,new_v))
            old_h = new_h # if error still big, make the new guess=old 
            old_v = new_v #or more of init guess to repeat
            i +=1
            if i > 50
            println("stopping")
            break
            end
        end

        if check_true(new_h,new_v) == true
            println("correct coordinates", new_h,new_v)
        end
end


function main()
    init_h, init_v = 0,0
    guessed_h, guessed_v = guess(init_h, init_v)
    correct(guessed_h,guessed_v)
end



main()